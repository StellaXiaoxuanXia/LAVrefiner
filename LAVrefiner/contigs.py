"""Contig identities for one VCF. Keep aliases, display names and file IDs separate."""

from dataclasses import dataclass
import re

from .exceptions import InputError


def strip_chr(name):
    """A single, case-sensitive alias. Reapplying it must give the same key."""
    # "chromosome_1" is a full word used by some assemblies, not "chr" + "omosome_1".
    key = name if name.startswith("chromosome") else name.removeprefix("chr")
    if not key or (key.startswith("chr") and not key.startswith("chromosome")) or key in (".", "*"):
        raise InputError(f"Invalid or ambiguous contig name {name!r} after removing 'chr'.")
    return key


def register_name(aliases, name, source):
    key = strip_chr(name)
    previous = aliases.setdefault(key, name)
    if previous != name:
        raise InputError(
            f"Contig alias collision in {source}: {previous!r} and {name!r} both map to "
            f"{key!r}. Use one name per contig in each file."
        )
    return key


def alias_index(names, source):
    index = {}
    for name in names:
        register_name(index, name, source)
    return index


def group_token(key, rank=None):
    """Bounded IDs even for very long or path-like scaffold names."""
    if key in ("X", "Y", "M", "MT") or re.fullmatch(r"[0-9]{1,64}", key):
        return key
    if rank is None:
        raise InputError("A scaffold group needs its VCF contig mapping.")
    return f"C{rank}"


@dataclass(frozen=True, slots=True)
class Contig:
    rank: int
    token: str
    output: str
    reference: str | None


class ContigTable:
    """The VCF dictionary is available even to process-vcf without a FASTA."""

    def __init__(self, header, fasta, style):
        if style not in ("strip-chr", "keep"):
            raise InputError(f"Unknown chromosome style {style!r}")
        self.style = style
        self.renamed = False
        self.aliases = {}
        self.by_name = {}
        # Only observed contigs with a conflicting declaration are changed.
        self.length_overrides = {}
        self.references = alias_index(fasta.references, "FASTA") if fasta is not None else {}
        for name in header.contigs:
            self.add(name)

    def add(self, name):
        if name not in self.by_name:
            key = register_name(self.aliases, name, "VCF")
            self.renamed |= key != name
            rank = len(self.by_name) + 1
            self.by_name[name] = Contig(
                rank, group_token(key, rank), name if self.style == "keep" else key,
                self.references.get(key),
            )
        return self.by_name[name]

    def write(self, path):
        with path.open("w") as out:
            out.write("order\tinput\tgroup_token\toutput\treference\n")
            for name, c in self.by_name.items():
                out.write(f"{c.rank}\t{name}\t{c.token}\t{c.output}\t{c.reference or '.'}\n")


# Only the structured contig ID is a name. Preserve attributes, record IDs,
# samples, genotypes, annotations and descriptions containing the same text.
_HEADER_ID = re.compile(
    r'(?P<prefix>(?:^##contig=<|,)\s*ID=)(?P<quote>"?)(?P<id>[^,>"]+)(?P=quote)(?=[,>])'
)
_BREAKEND = re.compile(r'([\[\]])([^\[\]]+)(:[0-9]+)\1')
_CHR2 = re.compile(r'(^|;)CHR2=([^;]+)')
_CONTIG_FIELD = re.compile(r'"(?:[^"\\]|\\.)*"|(?P<key>(?:^##contig=<|,)\s*length=)\d+(?=[,>])')


def checked_contig_line(line, table):
    """Use the verified length on an output contig, preserving quoted metadata."""
    if table is None or not table.length_overrides:
        return line
    match = _HEADER_ID.search(line)
    length = table.length_overrides.get(match["id"]) if match else None
    if length is None:
        return line
    return _CONTIG_FIELD.sub(
        lambda m: m["key"] + str(length) if m["key"] else m[0], line
    )


def register_contig_header(line, aliases, source):
    """Include declared contigs even in header-only or sliced text VCFs."""
    if line.startswith("##contig=<"):
        match = _HEADER_ID.search(line)
        if match:
            register_name(aliases, match["id"], source)


def token_order(token):
    """Preserve numeric order and distinguish e.g. 01 and 1."""
    if token.isdecimal():
        return (0, int(token), token)
    if token in ("X", "Y", "M", "MT"):
        return (1, ("X", "Y", "M", "MT").index(token), token)
    return (2, int(token[1:]), token)


def output_line(line, table):
    """Keep source bytes, including GT and numeric formatting, outside renamed fields."""
    if line.startswith(b"##contig=<"):
        text = checked_contig_line(line.decode(), table)
        return _HEADER_ID.sub(lambda m: m["prefix"] + m["quote"] +
                              table.by_name[m["id"]].output + m["quote"], text, count=1).encode()
    if line.startswith(b"#") or table.style == "keep" or not table.renamed:
        return line
    if not line.startswith(b"chr") and not any(t in line for t in (b"CHR2=", b"[", b"]")):
        return line
    chrom, rest = line.split(b"\t", 1)
    name = table.by_name[chrom.decode()].output
    text = name.encode() + b"\t" + rest if name.encode() != chrom else line
    if b"CHR2=" not in text and b"[" not in text and b"]" not in text:
        return text
    fields = text.split(b"\t", 8)
    fields[4] = _BREAKEND.sub(
        lambda m: m[1] + strip_chr(m[2]) + m[3] + m[1], fields[4].decode()
    ).encode()
    fields[7] = _CHR2.sub(
        lambda m: m[1] + "CHR2=" + (strip_chr(m[2]) if m[2] != "." else "."), fields[7].decode()
    ).encode()
    return b"\t".join(fields)
