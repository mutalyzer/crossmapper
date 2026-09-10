HGVS position crossmapper
=========================

.. image:: https://img.shields.io/github/last-commit/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper/graphs/commit-activity
.. image:: https://github.com/mutalyzer/crossmapper/actions/workflows/python-package.yml/badge.svg
   :target: https://github.com/mutalyzer/crossmapper/actions/workflows/python-package.yml
.. image:: https://readthedocs.org/projects/mutalyzer-crossmapper/badge/?version=latest
   :target: https://mutalyzer-crossmapper.readthedocs.io/en/latest
.. image:: https://img.shields.io/github/release-date/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper/releases
.. image:: https://img.shields.io/github/release/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper/releases
.. image:: https://img.shields.io/pypi/v/mutalyzer-crossmapper.svg
   :target: https://pypi.org/project/mutalyzer-crossmapper/
.. image:: https://img.shields.io/github/languages/code-size/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper
.. image:: https://img.shields.io/github/languages/count/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper
.. image:: https://img.shields.io/github/languages/top/mutalyzer/crossmapper.svg
   :target: https://github.com/mutalyzer/crossmapper
.. image:: https://img.shields.io/github/license/mutalyzer/crossmapper.svg
   :target: https://raw.githubusercontent.com/mutalyzer/crossmapper/master/LICENSE.md

----

This library provides an interface to convert (cross map) between different
HGVS numbering_ systems.

Converting between the transcript oriented ``c.`` or ``n.`` and the genomic oriented ``g.``
numbering systems can be difficult, especially when the transcript in question
resides on the complement strand. This library provides functions to convert between any HGVS
numbering system to standard (0-based) coordinates and vice versa.

**Features:**

- Support for genomic (``g.``, ``m.``, ``o.``) positions to standard coordinates and vice versa.
- Support for noncoding (``n.``, ``r.``) positions to standard coordinates and vice versa.
- Support for coding (``c.``) positions to standard coordinates and vice versa.
- Support for protein (``p.``) positions to standard coordinates and vice versa.
- Basic classes that can be used for loci other than genes or transcripts.

Please see ReadTheDocs_ for the latest documentation.

Quick start
-----------

The ``Coding`` class converts zero-based sequence coordinates to HGVS coding
points and back. Exon locations and the CDS are given as zero-based half-open
intervals.

.. code:: python

    >>> from mutalyzer_crossmapper import Coding
    >>> exons = [(5, 8), (11, 14)]
    >>> crossmap = Coding(exons, cds=(6, 12))
    >>> point = crossmap.coordinate_to_coding(11)
    >>> point
    CodingPoint(position=3, offset=0, region='')
    >>> crossmap.coding_to_coordinate(point)
    11

See the |library| for other numbering systems, intronic offsets, and
reverse complement transcripts.

.. _numbering: https://hgvs-nomenclature.org/stable/background/numbering/
.. _ReadTheDocs: https://mutalyzer-crossmapper.readthedocs.io
.. |library| replace:: `library <https://mutalyzer-crossmapper.readthedocs.io/en/latest/library.html>`__
