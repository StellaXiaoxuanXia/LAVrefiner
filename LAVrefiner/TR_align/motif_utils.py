import os
import sys
import pickle
import tempfile
import gzip
import hashlib
from ..contigs import register_contig_header, register_name, strip_chr
from ..exceptions import InputError
from collections import defaultdict

try:
    from rapidfuzz.distance import Levenshtein
except ImportError:
    Levenshtein = None

def _nested_dict_factory():
    return defaultdict(list)

class VcfIndexManager:
    @staticmethod
    def source_key(path):
        stat = os.stat(path)
        return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)

    @staticmethod
    def database_id(path):
        # The annotation database can be replaced with identical stat metadata,
        # particularly on shared filesystems with coarse timestamps.
        with open(path, 'rb') as stream:
            return hashlib.file_digest(stream, 'sha256').digest()

    def __init__(self, vcf_path, *, database_id=None):
        self.vcf_path = os.fspath(vcf_path)
        self.index_path = self.vcf_path + ".memory_index.v4.pkl"
        self.BIN_SIZE = 10000
        self.source = self.source_key(self.vcf_path)
        self.identity = database_id if database_id is not None else self.database_id(self.vcf_path)
        if not self.load_index():
            self.build_index()
        if self.source != self.source_key(self.vcf_path):
            raise RuntimeError("TR database changed while reading it. Retry with a stable file.")

    def _smart_open(self, path):
        if path.endswith(".gz"):
            return gzip.open(path, "rt", encoding="utf-8", errors="replace")
        return open(path, "r", encoding="utf-8", errors="replace")

    def build_index(self):
        print(f"[TR-Align] Building in-memory index for {self.vcf_path}...")
        print("           (This may take 1-2 mins for the first time, but will speed up alignment significantly)")
        
        aliases = {}
        count = 0
        self.tr_data = defaultdict(_nested_dict_factory)
        
        try:
            with self._smart_open(self.vcf_path) as f:
                for line in f:
                    if line.startswith("#"):
                        register_contig_header(line, aliases, "TR database")
                        continue
                    
                    parts = line.strip().split("\t")
                    if len(parts) < 8: continue
                    
                    chrom = register_name(aliases, parts[0], "TR database")
                    
                    try:
                        start = int(parts[1])
                        info_str = parts[7]
                        end = start + len(parts[3]) - 1 # Fallback
                        
                        motifs = []
                        for field in info_str.split(";"):
                            if field.startswith("END="):
                                end = int(field[4:])
                            elif field.startswith("RU="):
                                motifs = field[3:].split(",")
                        
                        if not motifs: continue

                        record = (start, end, motifs)
                        
                        start_bin = start // self.BIN_SIZE
                        end_bin = end // self.BIN_SIZE
                        
                        for b in range(start_bin, end_bin + 1):
                            self.tr_data[chrom][b].append(record)
                        
                        count += 1
                        if count % 100000 == 0:
                            print(f"           Indexed {count} records...", end="\r")
                            
                    except ValueError:
                        continue
                        
            print(f"\n[TR-Align] Index built. {count} records loaded into memory.")
            
        except InputError:
            raise
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"\n[Error] Failed to build index: {e}")
            sys.exit(1)

        # Concurrent workers may build the same index. Publish only complete
        # snapshots, and keep using memory if the database directory is read-only.
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=os.path.dirname(self.index_path) or ".",
                                             delete=False) as f:
                tmp = f.name
                pickle.dump(self.identity, f)
                pickle.dump(self.tr_data, f)
            if self.source == self.source_key(self.vcf_path):
                os.replace(tmp, self.index_path)
                tmp = None
        except OSError as exc:
            print(f"[Warning] TR index kept in memory only ({exc})")
        finally:
            if tmp is not None:
                try:
                    os.unlink(tmp)
                except OSError:
                    pass

    def load_index(self):
        try:
            with open(self.index_path, 'rb') as f:
                if pickle.load(f) != self.identity:
                    return False
                data = pickle.load(f)
                if not isinstance(data, defaultdict):
                    return False
                self.tr_data = data
        except FileNotFoundError:
            return False
        except Exception as exc:
            print(f"[Warning] Failed to load cache, rebuilding... ({exc})")
            return False
        print(f"[TR-Align] Loading cached index: {self.index_path}")
        return True

    def overlapping_loci(self, chrom, start, end):
        """Distinct loci intersecting the closed interval, in coordinate order."""
        chrom_key = strip_chr(chrom)
        bins = self.tr_data.get(chrom_key) or self.tr_data.get(chrom, {})
        loci = {}
        for b in range(start // self.BIN_SIZE, end // self.BIN_SIZE + 1):
            for left, right, motifs in bins.get(b, ()):
                if left <= end and start <= right:
                    # A locus spanning several bins must contribute only once.
                    # Equal coordinates keep the last record, as in search_region.
                    loci[left, right] = motifs
        return [(left, right, motifs) for (left, right), motifs in sorted(loci.items())]

    def search_region(self, chrom, start, end):
        chrom_key = strip_chr(chrom)

        start_bin = start // self.BIN_SIZE
        end_bin = end // self.BIN_SIZE

        best_match = None
        max_overlap_len = 0
        
        candidates = []
        for b in range(start_bin, end_bin + 1):
            if b in self.tr_data[chrom_key]:
                candidates.extend(self.tr_data[chrom_key][b])

        if not candidates and chrom_key != chrom:
             for b in range(start_bin, end_bin + 1):
                if b in self.tr_data[chrom]:
                    candidates.extend(self.tr_data[chrom][b])

        if not candidates: return None

        for (db_start, db_end, motifs) in candidates:
            o_s = max(start, db_start)
            o_e = min(end, db_end)
            
            if o_s <= o_e:
                overlap_len = o_e - o_s + 1
                
                if overlap_len >= max_overlap_len:
                    max_overlap_len = overlap_len
                    best_match = (db_start, db_end, motifs)
        
        if best_match:
            return (None, best_match[0], best_match[1], best_match[2])
            
        return None

class MotifOptimizer:
    @staticmethod
    def get_seq_change(ref, alt):
        if len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
            if len(ref) == 1: return alt[1:]
            if len(alt) == 1: return ref[1:]
            return alt[len(ref):] if len(alt) > len(ref) else ref[len(alt):] 
        return alt

    @staticmethod
    def decompose_structure(sequence, raw_motifs):
        if Levenshtein is None:
            raise ImportError("RapidFuzz is required for TR mode.")

        if not sequence: return [], 0
        
        N = len(sequence)
        UNK_PENALTY = 1
        
        dp = [float('inf')] * (N + 1)
        dp[0] = 0
        parent = [None] * (N + 1)
        
        motifs_data = []
        for i, m in enumerate(raw_motifs):
            m_len = len(m)
            threshold = max(2, int(m_len * 0.2))
            motifs_data.append((i, m, m_len, threshold))

        # --- DP ---
        for i in range(1, N + 1):
            # Option 1: UNK
            cost_unk = dp[i-1] + UNK_PENALTY
            if cost_unk < dp[i]:
                dp[i] = cost_unk
                parent[i] = (i-1, "UNK", None)
            
            # Option 2: Motif
            for m_id, m_seq, m_len, limit in motifs_data:
                min_sub = max(1, m_len - limit)
                max_sub = m_len + limit
                
                start_j = max(0, i - max_sub)
                end_j = i - min_sub
                if end_j < start_j: continue
                
                for j in range(start_j, end_j + 1):
                    if dp[j] == float('inf'): continue
                    sub = sequence[j:i]
                    
                    # Levenshtein distance check
                    dist = Levenshtein.distance(sub, m_seq)
                    if dist <= limit:
                        new_cost = dp[j] + dist
                        if new_cost < dp[i]:
                            dp[i] = new_cost
                            parent[i] = (j, "MOTIF", m_id)

        # --- Backtrack ---
        segments = [] 
        curr = N
        unk_buffer = []
        
        while curr > 0 and parent[curr] is not None:
            prev, desc, m_id = parent[curr]
            seq_slice = sequence[prev:curr]
            
            if desc == "UNK":
                unk_buffer.append(seq_slice)
            else:
                if unk_buffer:
                    full_unk = "".join(reversed(unk_buffer))
                    segments.append((full_unk, -1))
                    unk_buffer = []
                segments.append((seq_slice, m_id))
            curr = prev
            
        if unk_buffer:
            full_unk = "".join(reversed(unk_buffer))
            segments.append((full_unk, -1))
            
        return list(reversed(segments)), dp[N]
