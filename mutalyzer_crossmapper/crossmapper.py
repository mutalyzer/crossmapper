"""Conversions between coordinates and points in the HGVS numbering systems.

A coordinate is the zero-based index of a nucleotide in the reference
sequence. A point has a position in one of four numbering systems, genomic
(g./m./o.), noncoding (n./r.), coding (c.) or protein (p.), each
represented by its own dataclass. Outside the genomic system a point also
has an offset and a region. Conversions between numbering systems should be
done via a coordinate.
"""
from dataclasses import dataclass

from .multi_locus import (
    MultiLocus,
    Point,
    _check_coordinate_within_length,
    _check_location_end_within_length,
    _check_multi_locus,
)
from .locus import _check_locus, _check_int, _check_non_negative_int, _check_positive_int
from .location import _nearest_location

@dataclass(slots=True)
class GenomicPoint:
    """A position in the genomic numbering system (g./m./o.).

    :arg position: One-based position in the reference sequence, positive.
    """
    position: int

    def __post_init__(self) -> None:
        _check_int(self.position)
        if self.position <= 0:
            raise ValueError(f'Position {self.position} must be a positive integer.')

    def __str__(self) -> str:
        return f'{self.position}'


class Genomic():
    """Convert coordinates to and from genomic points (g./m./o.).

    The HGVS genomic numbering system runs over the reference sequence
    itself, one-based, so a conversion is a shift of one::

       coordinate        0    1    2    3    4
                         |    |    |    |    |
       point position    1    2    3    4    5

    >>> from mutalyzer_crossmapper import Genomic, GenomicPoint
    >>> crossmap = Genomic()
    >>> crossmap.coordinate_to_genomic(0)
    GenomicPoint(position=1)
    >>> crossmap.genomic_to_coordinate(GenomicPoint(position=1))
    0
    """

    def coordinate_to_genomic(self, coordinate: int, length: int | None = None) -> GenomicPoint:
        """Convert a coordinate to a genomic point dataclass (g./m./o.).

        :arg coordinate: Zero-based coordinate, non-negative.
        :arg length: Length of the reference sequence, None if unknown.

        :returns: Genomic point dataclass.

        :raises ValueError: If the coordinate is not a non-negative integer,
            if the length is not a positive integer, or if the coordinate
            goes outside of the reference sequence length.
        """
        _check_non_negative_int(coordinate)
        if length is not None:
            _check_positive_int(length)
            _check_coordinate_within_length(coordinate, length)
        return GenomicPoint(coordinate + 1)

    def genomic_to_coordinate(self, point: GenomicPoint) -> int:
        """Convert a genomic point dataclass (g./m./o.) to a coordinate.

        :arg point: Genomic point dataclass.

        :returns: Coordinate.
        """
        return point.position - 1


@dataclass(slots=True)
class NonCodingPoint(GenomicPoint):
    """A position in the noncoding numbering system (n./r.), with an offset
    and a region.

    A non-zero offset counts nucleotides from an exon boundary, into an
    intron or beyond the transcript. Within an intron either boundary may be
    used, but converting from a coordinate always gives the nearest one. The
    region is ``'u'`` upstream of the transcript and ``'d'`` downstream of
    it, and empty within it.

    :arg position: One-based transcript position, positive.
    :arg offset: Offset in nucleotides, with respect to the transcript.
    :arg region: One of ``''``, ``'u'`` or ``'d'``.
    """
    offset: int = 0
    region: str = ''

    allowed_regions = ['', 'u', 'd']

    def __post_init__(self) -> None:
        # Python version 3.11 and 3.10: cannot use super() due to conflicts with slots=True
        GenomicPoint.__post_init__(self)

        _check_int(self.offset)
        if self.region not in self.allowed_regions:
            raise ValueError(
                f'Region {self.region} is invalid, it must be a string from {self.allowed_regions}.'
            )

    def __str__(self) -> str:
        if self.offset == 0:
            return f'{self.region}{self.position}'
        if self.region in ('u', 'd'):
            return f'{self.region}{abs(self.offset)}'
        return f'{self.region}{self.position}{self.offset:+}'


class NonCoding(Genomic):
    """Convert coordinates to and from noncoding points (n./r.).

    On top of the functionality provided by the ``Genomic`` class, this class
    adds the noncoding numbering system.

    The positions run over the exons only, so an intron coordinate takes an
    offset with respect to the nearest exon boundary. For a transcript with
    exons ``[(5, 8), (11, 14)]``::

       coordinate        4    5    6    7    8    9   10   11   12   13   14
                         |    |    |    |    |    |    |    |    |    |    |
       point position    1    1    2    3    3    3    4    4    5    6    6
             offset     -1    0    0    0    1    2   -1    0    0    0    1
             region      u   ''   ''   ''   ''   ''   ''   ''   ''   ''    d

    >>> from mutalyzer_crossmapper import NonCoding, NonCodingPoint
    >>> crossmap = NonCoding([(5, 8), (11, 14)])

    The HGVS position "g.9" (coordinate ``8``) is equivalent to position
    "n.3+1".

    >>> crossmap.coordinate_to_noncoding(8)
    NonCodingPoint(position=3, offset=1, region='')
    >>> crossmap.noncoding_to_coordinate(NonCodingPoint(position=3, offset=1))
    8

    When the coordinate is upstream or downstream of the transcript, the
    region denotes on which side it lies. This makes it possible to
    distinguish between intronic positions and those outside of the
    transcript.

    >>> crossmap.coordinate_to_noncoding(4)
    NonCodingPoint(position=1, offset=-1, region='u')

    For a transcript that resides on the reverse complement strand, set
    ``inverted=True``::

       coordinate        4    5    6    7    8    9   10   11   12   13   14
                         |    |    |    |    |    |    |    |    |    |    |
       point position    6    6    5    4    4    3    3    3    2    1    1
             offset      1    0    0    0   -1    2    1    0    0    0   -1
             region      d   ''   ''   ''   ''   ''   ''   ''   ''   ''    u

    >>> inverted = NonCoding([(5, 8), (11, 14)], inverted=True)
    >>> inverted.coordinate_to_noncoding(8)
    NonCodingPoint(position=4, offset=-1, region='')
    """

    def __init__(
        self,
        locations: list[tuple[int, int]],
        inverted: bool = False,
        length: int | None = None,
    ) -> None:
        """Initialize a NonCoding object.

        :arg locations: List of exon locations as zero-based half-open
            intervals, sorted ascending and non-overlapping.
        :arg inverted: Orientation.
        :arg length: Length of the reference sequence, None if unknown.

        :raises ValueError: If the locations are not a non-empty list of
            valid exons, are out of order or overlapping, if the orientation
            is not a boolean, or if the length is not a positive integer
            large enough to contain the exons.
        """
        _check_multi_locus(locations, length)
        self._inverted = inverted
        self._noncoding = MultiLocus(locations, inverted=inverted, length=length)

    def coordinate_to_noncoding(self, coordinate: int) -> NonCodingPoint:
        """Convert a coordinate to a noncoding point dataclass (n./r.).

        :arg coordinate: Zero-based coordinate, non-negative.

        :returns: Noncoding point dataclass.

        :raises ValueError: If the coordinate is not a non-negative integer,
            or goes outside of the reference sequence length.
        """
        point = self._noncoding.to_position(coordinate)
        return NonCodingPoint(
            position=point.position + 1,
            offset=point.offset,
            region=point.region
        )

    def noncoding_to_coordinate(self, point: NonCodingPoint) -> int:
        """Convert a noncoding point dataclass (n./r.) to a coordinate.

        :arg point: Noncoding point dataclass.

        :returns: Coordinate.

        :raises ValueError: If the position is not at the boundary its region
            requires, or the offset has the wrong sign or reaches beyond the
            reference sequence length.
        :raises IndexError: If the offset reaches beyond the intron, the
            offset is at the wrong boundary, or the position exceeds the
            length of the transcript.
        """
        try:
            return self._noncoding.to_coordinate(
                Point(
                    position=point.position - 1,
                    offset=point.offset,
                    region=point.region
                )
            )
        except ValueError as error:
            if 'Position' in str(error):
                raise ValueError(str(error).replace(str(point.position - 1), str(point.position))) from error
            raise error
        except IndexError as error:
            if 'Position' in str(error):
                raise IndexError(str(error).replace(str(point.position - 1), str(point.position))) from error
            raise error


@dataclass(slots=True)
class CodingPoint(NonCodingPoint):
    """A position in the coding numbering system (c.), with an offset and
    a region.

    The region denotes the location of the position with respect to the CDS.
    This is needed in order to work with the HGVS "-" and "*" positions.

    :arg position: One-based position within its region, positive.
    :arg offset: Offset in nucleotides, with respect to the transcript.
    :arg region: ``'-'`` upstream of the CDS, ``''`` in the CDS, ``'*'``
        downstream of the CDS, or ``'u'`` and ``'d'`` outside the transcript.
    """
    allowed_regions = ['', 'u', 'd', '-', '*']


@dataclass(slots=True)
class ProteinPoint(CodingPoint):
    """A codon position in the protein numbering system (p.), with an offset
    and a region.

    :arg position: One-based codon position, positive.
    :arg offset: Offset in nucleotides, with respect to the transcript.
    :arg region: As for a coding position.
    :arg position_in_codon: Position within the codon, 1, 2 or 3.
    """
    position_in_codon: int = 1

    def __post_init__(self) -> None:
        CodingPoint.__post_init__(self)

        _check_int(self.position_in_codon)
        if self.position_in_codon not in (1, 2, 3):
            raise ValueError('Position_in_codon must be 1, 2, or 3.')

    def __str__(self) -> str:
        if self.offset == 0 and self.region == '':
            return f'{self.position}'
        return '?'


class Coding(NonCoding):
    """Convert coordinates to and from coding points (c.).

    On top of the functionality provided by the ``NonCoding`` class, this
    class adds the coding and the protein numbering systems. The positions
    are counted from the start of the CDS, and the region records whether a
    position lies before it, in it or after it. For a transcript with exons
    ``[(5, 8), (11, 14)]`` and CDS ``(6, 12)``::

       coordinate        4    5    6    7    8    9   10   11   12   13   14
                         |    |    |    |    |    |    |    |    |    |    |
       point position    1    1    1    2    2    2    3    3    1    2    2
             offset     -1    0    0    0    1    2   -1    0    0    0    1
             region      u    -   ''   ''   ''   ''   ''   ''    *    *    d

    >>> from mutalyzer_crossmapper import Coding, CodingPoint
    >>> crossmap = Coding([(5, 8), (11, 14)], (6, 12))

    The HGVS position "g.6" (coordinate ``5``) is equivalent to position
    "c.-1".

    >>> point = crossmap.coordinate_to_coding(5)
    >>> point
    CodingPoint(position=1, offset=0, region='-')
    >>> crossmap.coding_to_coordinate(point)
    5

    Likewise, the HGVS position "g.13" (coordinate ``12``) is equivalent to
    position "c.*1".

    >>> crossmap.coordinate_to_coding(12)
    CodingPoint(position=1, offset=0, region='*')

    The CDS spans a single codon here, so its three nucleotides are at the
    coordinates ``6``, ``7`` and ``11``, the last one on the other side of
    the intron.

    >>> crossmap.coordinate_to_protein(11)
    ProteinPoint(position=1, offset=0, region='', position_in_codon=3)
    """

    def __init__(
            self,
            locations: list[tuple[int, int]],
            cds: tuple[int, int],
            inverted: bool = False,
            length: int|None = None
    ) -> None:
        """Initialize a Coding object.

        :arg locations: List of exon locations as zero-based half-open
            intervals, sorted ascending and non-overlapping.
        :arg cds: Location of the CDS as a zero-based half-open interval,
            with each end within an exon or at one of its boundaries. The end
            of one exon and the start of the next describe the same CDS.
        :arg inverted: Orientation.
        :arg length: Length of the reference sequence, None if unknown.

        :raises ValueError: If the locations are not a non-empty list of
            valid exons, are out of order or overlapping, if either CDS
            boundary lies outside the transcript or strictly inside an
            intron, if the orientation is not a boolean, or if the length is
            not a positive integer large enough to contain the exons and the
            CDS.
        """
        NonCoding.__init__(self, locations, inverted=inverted, length=length)
        self._check_cds(cds, locations, length)

        cds_start = self._noncoding.to_position(cds[0])
        cds_end = self._noncoding.to_position(cds[1] - 1)
        exon_start = self._noncoding.to_position(locations[0][0])
        exon_end = self._noncoding.to_position(locations[-1][1] - 1)

        if self._inverted:
            self._coding = (
                cds_end.position + cds_end.offset,
                cds_start.position + cds_start.offset + 1
            )
            self._exons = (
                exon_end.position + exon_end.offset,
                exon_start.position + exon_start.offset + 1
            )
        else:
            self._coding = (
                cds_start.position + cds_start.offset,
                cds_end.position + cds_end.offset + 1
            )
            self._exons = (
                exon_start.position + exon_start.offset,
                exon_end.position + exon_end.offset + 1
            )

    def _check_cds(
        self,
        cds: tuple[int, int],
        locations: list[tuple[int, int]],
        length: int | None = None,
    ) -> None:
        """Check if the CDS is valid.

        Each CDS boundary must fall within an exon or coincide with an exon
        boundary. Because the CDS and exon intervals are half-open, the end
        of an exon and the start of the next exon represent the same
        position in the spliced transcript.
        """
        _check_locus(cds)
        if length is not None:
            _check_location_end_within_length(cds[1], length)

        for coordinate in cds:
            if coordinate < locations[0][0]:
                raise ValueError(
                    f'CDS boundary {coordinate} of {cds} lies before the first '
                    f'exon {locations[0]}.'
                )
            if coordinate > locations[-1][1]:
                raise ValueError(
                    f'CDS boundary {coordinate} of {cds} lies after the last '
                    f'exon {locations[-1]}.'
                )

            index = _nearest_location(locations, coordinate)
            start, end = locations[index]
            if start <= coordinate <= end:
                continue

            # The boundary is in the intron before or after the nearest exon.
            left_index = index - 1 if coordinate < start else index
            raise ValueError(
                f'CDS boundary {coordinate} of {cds} lies inside an intron between '
                f'exons {locations[left_index]} and {locations[left_index + 1]}.'
            )

    def _validate_point(self, position: int, region: str) -> None:
        """Validate a coding point model under HGVS rules.

        A position must stay within the stretch of the transcript that its
        region numbers. The ``'u'`` and ``'d'`` regions lie outside the
        transcript, so a position there anchors at the one its first or last
        nucleotide carries. Position ``1`` is also accepted upstream, and
        downstream when there is no 3' UTR.

        :arg position: Position.
        :arg region: Region.

        :raises ValueError: If the position is beyond the ``'-'``, ``''`` or
            ``'*'`` region it is in, or is not an anchor for the ``'u'`` or
            ``'d'`` region.
        """
        if region == 'u':
            if position not in (1, self._coding[0]):
                raise ValueError(f'Position {position} is not in upstream boundary.')
        if region == '-':
            if position not in range(1, self._coding[0] + 1):
                raise ValueError(f'Position {position} exceeds - region.')
        if region == '':
            if position not in range(1, self._coding[1] - self._coding[0] + 1):
                raise ValueError(f'Position {position} exceeds coding region.')
        if region == '*':
            if position not in range(1, self._exons[1] - self._coding[1] + 1):
                raise ValueError(f'Position {position} exceeds * region.')
        if region == 'd':
            allowed: tuple[int, ...]
            if self._exons[1] == self._coding[1]:
                # Without a 3' UTR the anchor is the last coding position,
                # and the degenerate correction anchors at position 1.
                allowed = (1, self._coding[1] - self._coding[0])
            else:
                allowed = (self._exons[1] - self._coding[1],)
            if position not in allowed:
                raise ValueError(f'Position {position} is not in downstream boundary.')


    def _coordinate_to_coding(self, coordinate: int) -> CodingPoint:
        """Convert a coordinate to a coding point dataclass (c.).

        A coordinate outside the transcript is given the ``'u'`` or ``'d'``
        region, leaving the degenerate point to ``coordinate_to_coding``.

        :arg coordinate: Zero-based coordinate, non-negative.

        :returns: Coding point dataclass (c.).
        """
        noncoding_point = self._noncoding.to_position(coordinate)

        position = noncoding_point.position
        offset = noncoding_point.offset
        region = noncoding_point.region

        if region == 'u':
            if self._exons[0] == self._coding[0]:
                position = 1
            else:
                position = self._coding[0]
        elif region == 'd':
            if self._exons[1] == self._coding[1]:
                position = self._coding[1] - self._coding[0]
            else:
                position = position - self._coding[1] + 1
        elif position < self._coding[0]:
            position = self._coding[0] - position
            region = '-'
        elif position >= self._coding[1]:
            position = position - self._coding[1] + 1
            region = '*'
        else:
            position = position - self._coding[0] + 1
            region = ''
        return CodingPoint(position=position, offset=offset, region=region)

    def coordinate_to_coding(self, coordinate: int, degenerate: bool = False) -> CodingPoint:
        """Convert a coordinate to a coding point dataclass (c.).

        A coordinate outside the transcript is given the ``'u'`` or ``'d'``
        region. With ``degenerate`` set it is expressed in the ``'-'`` or
        ``'*'`` region instead, by counting on past the end of the
        transcript, so only the outermost columns of the table above
        change::

           coordinate        4    5    6    7    8    9   10   11   12   13   14
                             |    |    |    |    |    |    |    |    |    |    |
           point position    2    1    1    2    2    2    3    3    1    2    3
                 offset      0    0    0    0    1    2   -1    0    0    0    0
                 region      -    -   ''   ''   ''   ''   ''   ''    *    *    *

        >>> from mutalyzer_crossmapper import Coding
        >>> crossmap = Coding([(5, 8), (11, 14)], (6, 12))
        >>> crossmap.coordinate_to_coding(4, degenerate=True)
        CodingPoint(position=2, offset=0, region='-')
        >>> crossmap.coordinate_to_coding(14, degenerate=True)
        CodingPoint(position=3, offset=0, region='*')

        :arg coordinate: Zero-based coordinate, non-negative.
        :arg degenerate: Return a degenerate coding point dataclass.

        :returns: Coding point dataclass (c.).

        :raises ValueError: If the coordinate is not a non-negative integer,
            or goes outside of the reference sequence length.
        """
        point = self._coordinate_to_coding(coordinate)

        if not degenerate:
            return point

        offset = point.offset
        if point.region == 'u':
            if self._coding[0] == 0:
                position = -offset
            else:
                position = point.position - offset
            return CodingPoint(position=position, offset=0, region='-')
        if point.region == 'd':
            if self._exons[1] == self._coding[1]:
                position = offset
            else:
                position = point.position + offset
            return CodingPoint(position=position, offset=0, region='*')
        return point

    def _coding_to_coordinate(self, point: CodingPoint) -> int:
        """Convert a coding point dataclass (c.) to a coordinate.

        A degenerate point is rejected rather than corrected, so the
        position must stay within the region it names.

        :arg point: Coding point dataclass (c.).

        :returns: Coordinate.
        """
        region = point.region
        position = point.position

        self._validate_point(position, region)

        # For missing 3' UTR or 5' UTR
        if region in ('u', 'd'):
            if region == 'u':
                position = 1
            if region == 'd':
                if self._coding[1] == self._exons[1]:
                    position = self._coding[1]
                else:
                    position = position + self._coding[1]
            return self._noncoding.to_coordinate(
                Point(position=position - 1, region=point.region, offset=point.offset)
            )

        if region == '':
            position = position + self._coding[0] - 1
        elif region == '-':
            position = self._coding[0] - position
        elif region == '*':
            position = self._coding[1] + position - 1

        try:
            return self._noncoding.to_coordinate(
                Point(position=position, region='', offset=point.offset)
            )
        except ValueError as error:
            if 'Position' in str(error):
                raise ValueError(str(error).replace(str(position), str(point.position))) from error
            raise

    def coding_to_coordinate(self, point: CodingPoint) -> int:
        """Convert a coding point dataclass (c.) to a coordinate.

        A degenerate point, one with offset zero whose position counts on
        past the end of the transcript in the ``'-'`` or ``'*'`` region, is
        silently corrected.

        :arg point: Coding point dataclass (c.).

        :returns: Coordinate.

        :raises ValueError: If the position is not in the region it claims,
            a non-zero offset is not at an exon boundary, the offset has
            the wrong sign, or the position or offset reaches beyond
            the sequence.
        :raises IndexError: If the offset reaches beyond the intron, or the
            offset is at the wrong boundary.
        """
        # Silently correct for degenerate points
        corrected = None
        if point.offset == 0:
            utr5_length = self._coding[0]
            utr3_length = self._exons[1] - self._coding[1]

            if point.region == '-' and point.position > utr5_length:
                corrected = CodingPoint(
                    position=utr5_length if utr5_length else 1,
                    offset=utr5_length - point.position,
                    region='u',
                )
            elif point.region == '*' and point.position > utr3_length:
                corrected = CodingPoint(
                    position=utr3_length if utr3_length else 1,
                    offset=point.position - utr3_length,
                    region='d',
                )

        if corrected is None:
            return self._coding_to_coordinate(point)

        try:
            return self._coding_to_coordinate(corrected)
        except ValueError as error:
            # The correction rewrote the point, so report what was given.
            raise ValueError(
                f'Position {point.position} of the {point.region} region '
                f'exceeds the sequence.'
            ) from error

    def coordinate_to_protein(self, coordinate: int) -> ProteinPoint:
        """Convert a coordinate to a protein point dataclass (p.).

        The position is that of the codon, with ``position_in_codon``
        selecting one of its three nucleotides. A codon may be split by an
        intron. For a transcript with exons ``[(5, 8), (11, 17)]`` and CDS
        ``(6, 15)``, the first codon is at the coordinates ``6``, ``7`` and
        ``11``::

           coordinate        5    6    7    8    9   10   11   12   13   14   15
                             |    |    |    |    |    |    |    |    |    |    |
           point position    1    1    1    1    1    1    1    2    2    2    1
                 offset      0    0    0    1    2   -1    0    0    0    0    0
                 region      -   ''   ''   ''   ''   ''   ''   ''   ''   ''    *
                 in codon    3    1    2    2    2    3    3    1    2    3    1

        >>> from mutalyzer_crossmapper import Coding
        >>> crossmap = Coding([(5, 8), (11, 17)], (6, 15))
        >>> crossmap.coordinate_to_protein(11)
        ProteinPoint(position=1, offset=0, region='', position_in_codon=3)
        >>> crossmap.coordinate_to_protein(12)
        ProteinPoint(position=2, offset=0, region='', position_in_codon=1)

        :arg coordinate: Zero-based coordinate, non-negative.

        :returns: Protein point dataclass (p.).

        :raises ValueError: If the coordinate is not a non-negative integer,
            or goes outside of the reference sequence length.
        """
        point = self.coordinate_to_coding(coordinate)

        position = point.position
        if point.region in ('-', 'u'):
            return ProteinPoint(
                position=-(-position // 3),
                position_in_codon=-position % 3 + 1,
                region=point.region,
                offset=point.offset
            )
        return ProteinPoint(
            position=(position + 2) // 3,
            position_in_codon=(position + 2) % 3 + 1,
            region=point.region,
            offset=point.offset
        )

    def protein_to_coordinate(self, point: ProteinPoint) -> int:
        """Convert a protein point dataclass (p.) to a coordinate.

        A degenerate point is silently corrected, as in
        ``coding_to_coordinate``.

        Note that conversion and validation are delegated to
        ``coding_to_coordinate``. Error messages may therefore report
        the intermediate coding nucleotide position rather than
        the supplied protein position.

        :arg point: Protein point dataclass (p.).

        :returns: Coordinate.

        :raises ValueError: If the position is not in the region it claims,
            a non-zero offset is not at an exon boundary, the offset has
            the wrong sign, or the position or offset reaches beyond
            the sequence.
        :raises IndexError: If the offset reaches beyond the intron, or the
            offset is at the wrong boundary.
        """
        if point.region in ('-', 'u'):
            position = 3 * point.position - point.position_in_codon + 1
        else:
            position = 3 * point.position + point.position_in_codon - 3

        return self.coding_to_coordinate(
            CodingPoint(position=position, offset=point.offset, region=point.region)
        )
