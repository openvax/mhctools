# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Helpers for writing temporary peptide input files for external predictors."""

from contextlib import ExitStack
from pathlib import Path
import tempfile

def make_writable_tempfile(prefix_number, prefix_name, suffix):
    prefix = "input_file_%d_%s" % (prefix_number, prefix_name)
    return tempfile.NamedTemporaryFile(
        "w",
        prefix=prefix,
        suffix=suffix,
        delete=False)

def create_input_peptides_files(
        peptides,
        max_peptides_per_file=None,
        group_by_length=False):
    """
    Creates one or more files containing one peptide per line,
    returns names of files.
    """
    if group_by_length:
        peptide_groups = {}
        for p in peptides:
            peptide_groups.setdefault(len(p), []).append(p)
    else:
        peptide_groups = {"": peptides}

    with ExitStack() as rollback:
        file_names = []
        for key, group in peptide_groups.items():
            file_number = 0
            input_file = None
            for i, p in enumerate(group):
                if input_file is None or (max_peptides_per_file and i % max_peptides_per_file == 0):
                    if input_file is not None:
                        input_file.close()
                    input_file = make_writable_tempfile(
                        prefix_number=file_number,
                        prefix_name=key,
                        suffix=".txt")
                    rollback.callback(Path(input_file.name).unlink, missing_ok=True)
                    rollback.callback(input_file.close)
                    file_names.append(input_file.name)
                    file_number += 1
                assert input_file is not None
                input_file.write("%s\n" % p)
            if input_file is not None:
                input_file.close()
        rollback.pop_all()  # The caller now owns the completed files.
    return file_names
