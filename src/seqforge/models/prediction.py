from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path

from seqforge.models.sequence import Sequence
from seqforge.services.structure_prediction import ProteinValidator


@dataclass
class PredictionRequest:
    """Represent a protein and an optional name for a structure prediction job."""

    sequence: Sequence
    job_name: str | None = None

    def __post_init__(self) -> None:
        self.validate()

    def validate(self) -> None:
        """Validate the protein and the job name.

        Raises:
            TypeError: If the sequence is not a Sequence object or a provided
                job name is not a string.
            InvalidProteinError: If the protein fails prediction validation.
            ValueError: If a provided job name is blank.
        """
        ProteinValidator().validate(self.sequence)

        if self.job_name is not None:
            if not isinstance(self.job_name, str):
                raise TypeError('Job name must be a string')
            if not self.job_name.strip():
                raise ValueError('Job name cannot be blank')


class PredictionStatus(Enum):
    """Represent the recorded state of a prediction job."""

    PREPARED = "prepared"
    COMPLETED = "completed"


class StructureFormat(Enum):
    """Identify the format of an imported structure."""

    MMCIF = "mmcif"


@dataclass
class PredictionResult:
    """Describe the validated structure saved for one prediction job."""

    job_id: str
    sequence_id: str
    structure_path: Path
    format: StructureFormat
    provider: str
    confidence_metrics: dict[str, float]


@dataclass
class PredictionJob:
    """Identify a prepared request and its original input record."""

    job_id: str
    batch_id: str
    sequence_id: str
    record_index: int
    request_path: Path
    provider: str
    status: PredictionStatus = field(default=PredictionStatus.PREPARED, init=False)

    def __post_init__(self) -> None:
        """Check the identifiers, record position and associated request file."""
        for value in (self.job_id, self.batch_id, self.sequence_id, self.provider):
            if not isinstance(value, str) or not value.strip():
                raise ValueError('Job identifiers and provider must be non-empty strings')
        if type(self.record_index) is not int or self.record_index < 1:
            raise ValueError('Record index must be a positive integer')
        if not self.request_path.is_file():
            raise FileNotFoundError(self.request_path)


class PredictionStage(Enum):
    """Identify the step at which a prediction record failed."""

    VALIDATION = "validation"
    PREPARATION = "preparation"


@dataclass
class FailedPrediction:
    """Describe a record that could not be prepared."""

    record_index: int
    sequence_id: str | None
    stage: PredictionStage
    error_type: str
    message: str

    def __post_init__(self) -> None:
        if type(self.record_index) is not int or self.record_index < 1:
            raise ValueError('Record index must be a positive integer')
        if not isinstance(self.stage, PredictionStage):
            raise TypeError('Expected a prediction stage')
        if not self.error_type.strip() or not self.message.strip():
            raise ValueError('Error type and message cannot be blank')


@dataclass
class BatchResult:
    """Collect prepared jobs and failed records from one input batch."""

    batch_id: str
    jobs: list[PredictionJob]
    failed_predictions: list[FailedPrediction]

    def __post_init__(self) -> None:
        if not self.batch_id.strip() or any(job.batch_id != self.batch_id for job in self.jobs):
            raise ValueError('All jobs must belong to the same named batch')
        if len({job.job_id for job in self.jobs}) != len(self.jobs):
            raise ValueError('Job identifiers must be unique')
        indices = {job.record_index for job in self.jobs}
        indices.update(failure.record_index for failure in self.failed_predictions)
        if indices != set(range(1, self.total_records + 1)):
            raise ValueError('Each input record must be accounted for once')

    @property
    def total_records(self) -> int:
        """Return the number of input records accounted for."""
        return len(self.jobs) + len(self.failed_predictions)
