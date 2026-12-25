"""Built-in multi-species reference metadata.

The registry covers the livestock/rodent assemblies used with ASTRA on the
server.  It is only metadata: genome FASTA/GTF/index files are external and are
never redistributed by the package.
"""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Dict, Iterable, Optional, Sequence, Tuple


def normalize_key(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value).strip().lower())


@dataclass(frozen=True)
class Species:
    key: str
    common_name: str
    scientific_name: str
    assembly: str
    ensembl_species: str
    ensembl_release: int
    chromosomes: Tuple[str, ...]
    aliases: Tuple[str, ...]
    annotation_filename: str

    @property
    def ensembl_prefix(self) -> str:
        return self.scientific_name.replace(" ", "_")

    @property
    def fasta_filename(self) -> str:
        return f"{self.ensembl_prefix}.{self.assembly}.dna.toplevel.fa.gz"

    @property
    def gtf_filename(self) -> str:
        return f"{self.ensembl_prefix}.{self.assembly}.{self.ensembl_release}.chr.gtf.gz"

    def fasta_url(self, release: Optional[int] = None) -> str:
        rel = release or self.ensembl_release
        return (
            f"https://ftp.ensembl.org/pub/release-{rel}/fasta/"
            f"{self.ensembl_species}/dna/{self.fasta_filename}"
        )

    def gtf_url(self, release: Optional[int] = None) -> str:
        rel = release or self.ensembl_release
        return (
            f"https://ftp.ensembl.org/pub/release-{rel}/gtf/"
            f"{self.ensembl_species}/{self.gtf_filename}"
        )



def _chromosomes(autosomes: int) -> Tuple[str, ...]:
    return tuple([str(i) for i in range(1, autosomes + 1)] + ["X", "Y", "MT"])


def _make(
    key: str,
    common_name: str,
    scientific_name: str,
    assembly: str,
    ensembl_species: str,
    autosomes: int,
    aliases: Sequence[str],
    release: int = 116,
) -> Species:
    return Species(
        key=key,
        common_name=common_name,
        scientific_name=scientific_name,
        assembly=assembly,
        ensembl_species=ensembl_species,
        ensembl_release=release,
        chromosomes=_chromosomes(autosomes),
        aliases=tuple(aliases),
        annotation_filename=f"{key}_refseq.ucsc",
    )


SPECIES: Dict[str, Species] = {
    "pig": _make(
        "pig", "pig", "Sus scrofa", "Sscrofa11.1", "sus_scrofa", 18,
        ["pig", "porcine", "sus_scrofa", "susscrofa", "sscrofa11.1"],
    ),
    "cow": _make(
        "cow", "cow", "Bos taurus", "ARS-UCD2.0", "bos_taurus", 29,
        ["cow", "cattle", "bovine", "bos_taurus", "bostaurus", "ars-ucd2.0"],
    ),
    "sheep": _make(
        "sheep", "sheep", "Ovis aries", "ARS-UI_Ramb_v3.0", "ovis_aries", 26,
        ["sheep", "ovine", "ovis_aries", "ovisaries", "ars-ui_ramb_v3.0"],
    ),
    "rat": _make(
        "rat", "rat", "Rattus norvegicus", "GRCr8", "rattus_norvegicus", 20,
        ["rat", "rattus_norvegicus", "rattusnorvegicus", "grcr8"],
    ),
}

# Pre-existing human/mouse annotation keys and common synonyms.  These are not
# Ensembl-reference bundles, but -g should accept the common names too.
_HUMAN_MOUSE_ALIASES = {
    "hg38": ("hg38", "grch38", "human", "homo_sapiens"),
    "hg19": ("hg19", "grch37"),
    "mm39": ("mm39", "grcm39", "mouse", "mus_musculus"),
    "mm10": ("mm10", "grcm38"),
    "mm9": ("mm9",),
    "hg18": ("hg18",),
    "mm8": ("mm8",),
}
GENOME_ALIASES: Dict[str, str] = {
    normalize_key(alias): canonical
    for canonical, aliases in _HUMAN_MOUSE_ALIASES.items()
    for alias in aliases
}

for _sp in SPECIES.values():
    for _alias in ( _sp.key, _sp.scientific_name, _sp.assembly, *_sp.aliases ):
        GENOME_ALIASES[normalize_key(_alias)] = _sp.key


def get_species(value: str) -> Species:
    norm = normalize_key(value)
    for sp in SPECIES.values():
        for candidate in (sp.key, sp.common_name, sp.scientific_name, sp.assembly, *sp.aliases):
            if normalize_key(candidate) == norm:
                return sp
    raise KeyError(
        f"Unknown species {value!r}; built-in species: "
        + ", ".join(sorted(SPECIES))
    )


def species_for_genome(genome: str) -> Optional[Species]:
    norm = normalize_key(genome)
    for sp in SPECIES.values():
        if norm in {normalize_key(x) for x in (sp.key, sp.common_name, sp.scientific_name, sp.assembly, *sp.aliases)}:
            return sp
    return None


def list_species() -> Iterable[Species]:
    return SPECIES.values()
