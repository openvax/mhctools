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

"""Context manager for cleaning up temporary files and directories."""

import logging
import os
import shutil


logger = logging.getLogger(__name__)


class CleanupFiles:
    """Context manager that deletes temporary files and directories on exit.

    Parameters
    ----------
    files : iterable of file-like objects, optional
        Open or closed file objects to close and unlink on exit.
    filenames : iterable of path-like, optional
        File paths to remove on exit.
    dictionaries : iterable of dict, optional
        Dictionaries whose values are file objects to close and unlink on exit.
    directories : iterable of path-like, optional
        Directory paths to remove recursively on exit.
    """

    def __init__(
            self,
            files=None,
            filenames=None,
            dictionaries=None,
            directories=None):
        self.files = list(files) if files is not None else []
        self.filenames = list(filenames) if filenames is not None else []
        self.dictionaries = list(dictionaries) if dictionaries is not None else []
        self.directories = list(directories) if directories is not None else []

    def __enter__(self):
        return self

    def __exit__(self, exc_type, value, traceback):
        files = list(self.files)

        # Extend local list with all values from tracked dictionaries without
        # mutating self.files in-place.
        for d in self.dictionaries:
            files.extend(d.values())

        for f in files:
            name = f.name if hasattr(f, "name") else str(f)
            logger.debug("Cleaning up %s", name)
            try:
                f.close()
            except Exception as exc:
                logger.debug("Failed to clean up %s: %s", name, exc)

            file_name = getattr(f, "name", None)
            if isinstance(file_name, (str, bytes, os.PathLike)):
                try:
                    os.remove(file_name)
                except OSError as exc:
                    logger.debug("Failed to clean up %s: %s", file_name, exc)

        for name in self.filenames:
            logger.debug("Cleaning up %s", name)
            try:
                os.remove(name)
            except OSError as exc:
                logger.debug("Failed to clean up %s: %s", name, exc)

        for dirname in self.directories:
            logger.debug("Removing directory %s", dirname)
            try:
                shutil.rmtree(dirname)
            except OSError as exc:
                logger.debug("Failed to clean up %s: %s", dirname, exc)
