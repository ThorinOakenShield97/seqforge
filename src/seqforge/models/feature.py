from dataclasses import dataclass


@dataclass
class Feature:
    """Represent one annotation row using 1-based inclusive GFF3 coordinates."""

    seqid: str
    source:str
    type: str
    start: int
    end: int
    score: float | None
    strand: str
    phase: int | None
    attributes: dict[str, str | list[str]]

    @property
    def id(self) -> str | None:
        value = self.attributes.get("ID")

        if isinstance(value,str):
            return value
        
        return None

    @property
    def name(self) -> str | None:

        name = self.attributes.get("Name")

        if isinstance(name,str):
            return name

        return None

    @property
    def parent(self) -> str | list[str] | None:

        parent = self.attributes.get("Parent")

        if isinstance(parent,str) or isinstance(parent,list):
            return parent

        return None
