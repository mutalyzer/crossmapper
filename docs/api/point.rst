Point
=====

The following point classes encode the HGVS numbering systems and use a
one-based ``position`` field.

.. autoclass:: mutalyzer_crossmapper.crossmapper.GenomicPoint
    :inherited-members:
    :members:

.. autoclass:: mutalyzer_crossmapper.crossmapper.NonCodingPoint
    :inherited-members:
    :members:

.. autoclass:: mutalyzer_crossmapper.crossmapper.CodingPoint
    :inherited-members:
    :members:

.. autoclass:: mutalyzer_crossmapper.crossmapper.ProteinPoint
    :inherited-members:
    :members:

The internal point classes use zero-based positions relative to a locus or
concatenated loci.

.. autoclass:: mutalyzer_crossmapper.locus.Point
    :members:

.. autoclass:: mutalyzer_crossmapper.multi_locus.Point
    :members:
