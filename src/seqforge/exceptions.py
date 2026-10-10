class InvalidFastaError(Exception):
    """Raised when a FASTA file is malformed."""

class InvalidFastqError(Exception):
    """Raised when a FASTQ file is malformed."""

class InvalidGff3Error(Exception):
    """Raised when a GFF3 file is malformed."""