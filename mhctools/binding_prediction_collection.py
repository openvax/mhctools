# Copyright (c) 2017. Mount Sinai School of Medicine
#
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

"""Serializable collection of legacy `BindingPrediction` records."""

from collections import defaultdict
import inspect
import os.path

import pandas as pd
from serializable import Serializable

from .binding_prediction import BindingPrediction
from .pred import Kind, PeptideResult

_HASHED_ELEMENTS_PER_END = 4


class BindingPredictionCollection(Serializable):
    """Collection of `BindingPrediction` objects with DataFrame and Prediction conversions."""

    def __init__(
            self,
            elements,
            distinct=False,
            sort_key=None,
            sources=None):
        """
        Parameters
        ----------
        elements : iterable of BindingPrediction
            BindingPrediction records copied into a new list.

        distinct : bool, optional
            Keep only the first occurrence of each element when True.

        sort_key : callable, optional
            Function mapping each element to a sort key.

        sources : set of str, str, path-like, or None, optional
            Source identifiers (e.g. file paths) associated with this collection.
        """
        self.distinct = distinct
        if distinct:
            elements = list(dict.fromkeys(elements))
        else:
            elements = list(elements)
        self.sort_key = sort_key
        if self.sort_key is not None:
            elements = sorted(elements, key=sort_key)
        self.elements = elements
        if sources is None:
            normalized_sources = set()
        elif isinstance(sources, os.PathLike):
            normalized_sources = {os.fspath(sources)}
        elif isinstance(sources, (str, bytes)):
            normalized_sources = {sources}
        else:
            normalized_sources = set(sources)
        self.sources = normalized_sources

    def to_dict(self):
        """Return constructor arguments needed to rebuild this collection."""
        return {
            "elements": self.elements,
            "distinct": self.distinct,
            "sort_key": self.sort_key,
            "sources": self.sources,
        }

    def to_json(self):
        """Return a JSON representation of this collection."""
        sort_key = self.sort_key
        if inspect.isroutine(sort_key):
            qualified_name = getattr(sort_key, "__qualname__", None)
            module_name = getattr(sort_key, "__module__", None)
            if qualified_name is None or module_name is None or "<" in qualified_name:
                raise ValueError(
                    "Can't save %s as JSON: its sort_key %r can't be looked up "
                    "by name when loading. Use a function defined at the top "
                    "level of a module instead of a lambda or nested "
                    "function." % (type(self).__name__, sort_key)
                )
        return super().to_json()

    def clone_with_new_elements(
            self,
            new_elements,
            drop_keywords=(),
            rename_dict=None,
            extra_kwargs=None):
        """Create a new collection of the same class with replaced elements."""
        kwargs = {
            "elements": new_elements,
            "distinct": self.distinct,
            "sort_key": self.sort_key,
            "sources": self.sources,
        }
        for name in drop_keywords:
            kwargs.pop(name)
        for old_name, new_name in (rename_dict or {}).items():
            kwargs[new_name] = kwargs.pop(old_name)
        kwargs.update(extra_kwargs or {})
        return self.__class__(**kwargs)

    @property
    def source(self):
        """Return the single source associated with this collection."""
        if len(self.sources) == 0:
            raise ValueError("No source associated with %s" % self.__class__.__name__)
        if len(self.sources) > 1:
            raise ValueError("Multiple sources for %s" % self.__class__.__name__)
        return next(iter(self.sources))

    @property
    def path(self):
        """Alias for ``source`` kept for backward compatibility."""
        return self.source

    @property
    def filenames(self):
        """Sorted basenames of non-empty source paths."""
        names = (os.path.basename(source) for source in self.sources if source)
        return sorted(name for name in names if name)

    @property
    def filename(self):
        """First entry of ``filenames``; raises ValueError when empty."""
        names = self.filenames
        if len(names) == 0:
            raise ValueError(
                "No source file associated with %s" % self.__class__.__name__
            )
        return names[0]

    def short_string(self):
        """Compact string summary without listing elements."""
        source_str = ""
        if self.sources:
            source_str = " from '%s'" % ",".join(
                sorted(str(source) for source in self.sources)
            )
        return "<%s%s with %d elements>" % (
            self.__class__.__name__,
            source_str,
            len(self),
        )

    def to_string(self, limit=None):
        """Format the collection, showing up to ``limit`` elements."""
        if limit is not None and limit < 0:
            raise ValueError("limit must not be negative, got %r" % (limit,))
        lines = [self.short_string()]
        lines.extend("  -- %s" % (element,) for element in self.elements[:limit])
        if limit is not None and len(self) > limit:
            lines.append("  ... and %d more" % (len(self) - limit))
        return "\n".join(lines)

    def __str__(self):
        return self.to_string(limit=50)

    def __len__(self):
        return len(self.elements)

    def __iter__(self):
        return iter(self.elements)

    def __getitem__(self, idx):
        return self.elements[idx]

    def __eq__(self, other):
        if self is other:
            return True
        return (
            self.__class__ == other.__class__
            and len(self) == len(other)
            and self.sources == other.sources
            and all(x == y for (x, y) in zip(self, other))
        )

    def __hash__(self):
        elements = self.elements
        count = len(elements)
        if count > 2 * _HASHED_ELEMENTS_PER_END:
            elements = [
                *elements[:_HASHED_ELEMENTS_PER_END],
                *elements[-_HASHED_ELEMENTS_PER_END:],
            ]
        sampled = tuple(
            (element.__class__, len(element))
            if isinstance(element, BindingPredictionCollection)
            else element
            for element in elements
        )
        try:
            return hash((self.__class__, count, sampled))
        except TypeError:
            return hash((self.__class__, count))

    def filter(self, filter_fn):
        """Return a new collection containing elements where ``filter_fn`` is truthy."""
        return self.clone_with_new_elements(
            [element for element in self.elements if filter_fn(element)]
        )

    def groupby(self, key_fn):
        """Group elements by ``key_fn(element)`` into collections of the same class."""
        result_dict = defaultdict(list)
        for element in self:
            result_dict[key_fn(element)].append(element)
        return {
            key: self.clone_with_new_elements(elements)
            for key, elements in result_dict.items()
        }

    def multi_groupby(self, key_fn):
        """Group elements by each key yielded by ``key_fn(element)``."""
        result_dict = defaultdict(list)
        for element in self:
            for key in key_fn(element):
                result_dict[key].append(element)
        return {
            key: self.clone_with_new_elements(elements)
            for key, elements in result_dict.items()
        }

    def filter_above_threshold(
            self,
            key_fn,
            value_dict,
            threshold,
            default_value=0.0):
        """Keep elements whose ``value_dict[key_fn(element)]`` exceeds ``threshold``."""
        return self.filter(
            lambda x: value_dict.get(key_fn(x), default_value) > threshold
        )

    def filter_any_above_threshold(
            self,
            multi_key_fn,
            value_dict,
            threshold,
            default_value=0.0):
        """Keep elements where any key from ``multi_key_fn(element)`` exceeds ``threshold``."""
        return self.filter(
            lambda x: any(
                value_dict.get(key, default_value) > threshold
                for key in multi_key_fn(x)
            )
        )

    def to_dataframe(
            self,
            columns=BindingPrediction.fields + ("length",)):
        """
        Converts collection of BindingPrediction objects to DataFrame
        """
        return pd.DataFrame.from_records(
            [tuple([getattr(x, name) for name in columns]) for x in self],
            columns=columns)

    def to_csv(self, path, index=False, *, sep=",", columns=None):
        """Write ``to_dataframe()`` to a delimited text file."""
        df = self.to_dataframe()
        if columns is not None and len(df) == 0:
            df = df.reindex(columns=columns)
        return df.to_csv(path, index=index, sep=sep, columns=columns)

    def to_preds(self, kind=Kind.pMHC_affinity, predictor_version="", *, model_identity=None):
        """Convert all BindingPredictions to Prediction objects.

        Returns a list of Prediction (not grouped into PeptideResult, since
        BindingPredictionCollection has no peptide-position grouping).
        ``predictor_version`` supplies the owning model's provenance, which
        the legacy rows cannot represent; omission leaves it unknown.
        """
        return [bp.to_pred(kind=kind, predictor_version=predictor_version,
                           model_identity=model_identity) for bp in self]

    def to_peptide_preds(self, kind=Kind.pMHC_affinity, predictor_version="", *, model_identity=None):
        """Convert to a list of PeptideResult, grouped by (peptide, offset, source).

        Each PeptideResult contains all alleles for one peptide position.
        ``predictor_version`` supplies the owning model's provenance, which
        the legacy rows cannot represent; omission leaves it unknown.
        """
        groups = defaultdict(list)
        for bp in self:
            key = (bp.peptide, bp.offset, bp.source_sequence_name)
            groups[key].append(bp.to_pred(kind=kind, predictor_version=predictor_version,
                                          model_identity=model_identity))
        return [PeptideResult(preds=tuple(preds)) for preds in groups.values()]
