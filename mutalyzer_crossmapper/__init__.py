from email.utils import parseaddr
from importlib.metadata import PackageNotFoundError, metadata
from re import split

from .crossmapper import (
    Coding,
    CodingPoint,
    Genomic,
    GenomicPoint,
    NonCoding,
    NonCodingPoint,
    ProteinPoint,
)
from .location import nearest_location
from .locus import Locus
from .multi_locus import MultiLocus, Point


def _extract(key: str, delim: str = r'[^\s\S]', index: int = 0) -> str:
    try:
        fields = metadata(__package__)
    except PackageNotFoundError:
        return '<NO DATA>'
    if key not in fields:
        return '<NO DATA>'
    return split(delim, fields[key])[index]


def doc_split(func):
    return func.__doc__.split("\n\n")[0]


_url = _extract('Project-URL', r', ', 1)
_year = '2009-2026'

project = _extract('Name')
release = _extract('Version')
author, _email = parseaddr(_extract('Author-email'))
description = _extract('Summary')
copyright = f'{_year} by {author} <{_email}>'
info = f'''{project} version {release}

Copyright (c) {copyright}
Homepage: {_url}'''
