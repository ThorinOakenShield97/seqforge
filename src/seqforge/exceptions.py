class InvalidFastaError(Exception):
    """Raised when a FASTA file is malformed."""

class InvalidFastqError(Exception):
    """Raised when a FASTQ file is malformed."""

class InvalidGff3Error(Exception):
    """Raised when a GFF3 file is malformed."""

class InvalidProteinError(Exception):
    """Raised when a protein is invalid for structure prediction."""

class IncompatibleProviderInputError(Exception):
    """Raised when an input is incompatible with a prediction provider."""

class InvalidPredictionResultError(Exception):
    """Raised when a prediction result cannot be matched to a prepared job."""
