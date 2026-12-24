import json
import re
from pathlib import Path

from seqforge.exceptions import IncompatibleProviderInputError
from seqforge.models.prediction import PredictionRequest
from seqforge.models.sequence import Sequence


class AlphaFoldValidator:
    """Validate a single protein chain for AlphaFold Server."""

    def validate(self, sequence: Sequence) -> None:
        """Check the length of one unmodified protein submitted in a single copy.

        Args:
            sequence: Protein sequence already validated by ProteinValidator.

        Raises:
            IncompatibleProviderInputError: If the length exceeds the supported
                range for one chain.
        """
        # With one unmodified chain, each residue uses one token of the job budget.
        if not 4 <= sequence.length() <= 5000:
            raise IncompatibleProviderInputError(
                'AlphaFold Server requires 4 to 5000 residues for a single protein'
            )


def write_alphafold_request(request: PredictionRequest, path: Path, *, job_id: str | None = None) -> None:
    """Write a single protein job to a JSON file for manual upload to AlphaFold Server.

    Args:
        request: Protein and optional job name. The sequence ID is the default name.
        path: New file in an existing output directory.
        job_id: Optional identifier to include in the server job name for tracking.

    Raises:
        TypeError: If the request fields have incompatible types.
        ValueError: If the job name is blank.
        InvalidProteinError: If the request contains an invalid protein.
        IncompatibleProviderInputError: If the protein is incompatible with the server.
        FileExistsError: If the output file already exists.
        OSError: If the file cannot be created or written.
    """
    # The request and its Sequence can both change after construction.
    request.validate()
    AlphaFoldValidator().validate(request.sequence)

    name = request.job_name if request.job_name is not None else request.sequence.id
    # Keep server labels short and portable. Job metadata retains the full FASTA title.
    name = re.sub(r'[^A-Za-z0-9_-]+', '_', name)[:24].strip('_-') or 'protein'
    if job_id is not None:
        name = f'{job_id}_{name}'

    job = {
        "name": name,
        "modelSeeds": [],
        "sequences": [
            {"proteinChain": {"sequence": request.sequence.sequence.upper(), "count": 1}}
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    }

    contents = json.dumps([job], indent=2)
    output = path.open("x", encoding="utf-8")
    try:
        with output:
            output.write(contents + "\n")
    except OSError:
        path.unlink(missing_ok=True)
        raise
