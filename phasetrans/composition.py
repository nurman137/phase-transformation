"""Steel chemical composition (wt%) and carbon equivalents."""
from dataclasses import asdict, dataclass, field

ELEMENTS = ("C", "Si", "Mn", "P", "S", "Cu", "Ni", "Cr", "Mo", "V", "Nb",
            "Ti", "Al", "B", "N", "W", "As")


@dataclass(frozen=True)
class Composition:
    """Chemical composition in weight percent. Missing elements are zero."""
    C: float
    Si: float = 0.0
    Mn: float = 0.0
    P: float = 0.0
    S: float = 0.0
    Cu: float = 0.0
    Ni: float = 0.0
    Cr: float = 0.0
    Mo: float = 0.0
    V: float = 0.0
    Nb: float = 0.0
    Ti: float = 0.0
    Al: float = 0.0
    B: float = 0.0
    N: float = 0.0
    W: float = 0.0
    As: float = 0.0
    name: str = "unnamed"
    provenance: str = "user supplied"
    notes: tuple = field(default_factory=tuple)

    def __post_init__(self):
        for el in ELEMENTS:
            value = getattr(self, el)
            if not isinstance(value, (int, float)) or value != value:
                raise ValueError(f"{el} must be a finite number")
            if value < 0:
                raise ValueError(f"{el} must be non-negative (wt%)")
        if sum(getattr(self, el) for el in ELEMENTS) >= 100:
            raise ValueError("total alloy content must be below 100 wt%")

    @classmethod
    def from_dict(cls, data):
        known = set(ELEMENTS) | {"name", "provenance", "notes"}
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"unknown composition keys: {sorted(unknown)}")
        data = dict(data)
        if "notes" in data:
            data["notes"] = tuple(data["notes"])
        return cls(**data)

    def to_dict(self):
        d = asdict(self)
        d["notes"] = list(self.notes)
        return d

    # ----- carbon equivalents -------------------------------------------
    @property
    def ce_iiw(self):
        """IIW carbon equivalent."""
        return (self.C + self.Mn / 6 + (self.Cr + self.Mo + self.V) / 5
                + (self.Ni + self.Cu) / 15)

    @property
    def pcm(self):
        """Ito-Bessyo cracking parameter Pcm."""
        return (self.C + self.Si / 30 + (self.Mn + self.Cu + self.Cr) / 20
                + self.Ni / 60 + self.Mo / 15 + self.V / 10 + 5 * self.B)


# DEMO: typical DH36 heat, chosen inside common class-society DH36 limits
# (C <= 0.18, Mn 0.90-1.60, Si 0.10-0.50, Nb 0.02-0.05, Ti <= 0.02,
# Cu <= 0.35, Cr <= 0.20, Ni <= 0.40, Mo <= 0.08, Al >= 0.015).
# Not a mill certificate and not the thesis specimen.
DH36_TYPICAL = Composition(
    C=0.14, Si=0.30, Mn=1.40, P=0.015, S=0.005, Cu=0.02, Ni=0.02, Cr=0.02,
    Mo=0.005, V=0.0, Nb=0.03, Ti=0.01, Al=0.03, B=0.0, N=0.005,
    name="DH36 typical (DEMO)",
    provenance="DEMO assumption: typical values inside DH36 class limits; "
               "not a certificate",
    notes=("Replace with the mill certificate of the actual plate.",),
)
