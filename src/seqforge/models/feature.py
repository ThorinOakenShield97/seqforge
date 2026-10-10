from dataclasses import dataclass


@dataclass
class Feature:
    seqid: str
    source:str
    type: str
    start: int
    end: int
    score: float | None
    strand: str
    phase: int | None
    attributes: dict[str, str | list[str]]