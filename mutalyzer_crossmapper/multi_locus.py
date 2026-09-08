"""Conversions between coordinates and points for multiple loci.

The loci are typically the exons of a transcript, with the gaps between them
its introns. They must be sorted and must not overlap, both of which are
checked on construction. Zero-based positions run continuously across them,
as if the loci were joined end to end. A coordinate that falls in a gap
between two loci is expressed as an offset from the nearest locus boundary.
"""
from bisect import bisect_right
from itertools import accumulate
from dataclasses import dataclass

from .location import _nearest_location
from .locus import Locus, _check_locus, _check_non_negative_int, _check_positive_int
from .locus import Point as LocusPoint


@dataclass(slots=True)
class Point(LocusPoint):
    """A position within multiple loci, with an offset and a region.

    The region is ``'u'`` upstream of the joined loci and ``'d'`` downstream,
    and empty everywhere in between, including in a gap between two loci.
    Upstream is at the lower coordinates only when not inverted.

    :arg position: Zero-based position within the concatenated loci.
    :arg offset: Offset relative to a locus boundary.
    :arg region: One of ``''``, ``'u'`` or ``'d'``.
    """

    region: str = ''

    def __post_init__(self) -> None:
        LocusPoint.__post_init__(self)
        if self.region not in ('', 'u', 'd'):
            raise ValueError(
                f'Region {self.region} is invalid, it must be a string from "", "u" or "d".'
            )


def _check_coordinate_within_length(value: int, length: int) -> None:
    """Check if a zero-based coordinate is within reference length."""
    if value >= length:
        raise ValueError(
            f'Coordinate {value} is not within the bounds of the reference length {length}.'
        )


def _check_location_end_within_length(value: int, length: int) -> None:
    """Check if a half-open interval end is within reference length."""
    if value > length:
        raise ValueError(
            f'Location end {value} is inconsistent with reference length {length}.'
        )


def _check_multi_locus(locations: list[tuple[int, int]], length: int | None = None) -> None:
    """Check if the locations list is valid."""
    if not locations or not isinstance(locations, list):
        raise ValueError('Locations must be a non-empty list of tuples.')

    for locus in locations:
        _check_locus(locus)

    for l1, l2 in zip(locations, locations[1:]):
        if l2[0] < l1[0]:
            raise ValueError(f'Locus {l1} and locus {l2} are not in ascending order.')
        if l2[0] < l1[1]:
            raise ValueError(f'Locus {l1} and locus {l2} are overlapping.')

    if length is not None:
        _check_positive_int(length)
        _check_location_end_within_length(locations[-1][1], length)


def _offsets(locations: list[tuple[int, int]], orientation: int) -> list[int]:
    """For each location, calculate the length of the preceding locations.

    :arg locations: List of locations.
    :arg orientation: Direction of locations.

    :returns: List of cumulative location lengths.
    """
    return [0] + list(accumulate(map(lambda x: x[1] - x[0], locations[::orientation][:-1])))


class MultiLocus():
    """Convert coordinates to and from points across multiple loci.

    For ``MultiLocus([(10, 13), (16, 19)])``, positions 0 to 2 cover the first
    locus and 3 to 5 the second. A coordinate in a gap between two loci takes
    an offset from whichever locus boundary is nearest. When a gap is of odd
    length, its middle coordinate is arbitrarily given a positive offset::

       coordinate        9   10   11   12   13   14   15   16   17   18   19
                         |    |    |    |    |    |    |    |    |    |    |
       point position    0    0    1    2    2    2    3    3    4    5    5
             offset     -1    0    0    0    1    2   -1    0    0    0    1
             region      u   ''   ''   ''   ''   ''   ''   ''   ''   ''    d

    >>> from mutalyzer_crossmapper.multi_locus import MultiLocus, Point
    >>> multi_locus = MultiLocus([(10, 13), (16, 19)])
    >>> multi_locus.to_position(14)
    Point(position=2, offset=2, region='')
    >>> multi_locus.to_coordinate(Point(position=2, offset=2, region=''))
    14

    Only the offset staying within the gap is enforced, so a coordinate
    there can also be described from the other locus. Converting back always
    gives the nearest boundary form.

    >>> multi_locus.to_coordinate(Point(position=3, offset=-2, region=''))
    14
    >>> multi_locus.to_coordinate(Point(position=3, offset=-4, region=''))
    Traceback (most recent call last):
    IndexError: Offset -4 exceeds intron length.

    For loci on the reverse-complement strand, set ``inverted=True``::

       coordinate        9   10   11   12   13   14   15   16   17   18   19
                         |    |    |    |    |    |    |    |    |    |    |
       point position    5    5    4    3    3    2    2    2    1    0    0
             offset      1    0    0    0   -1    2    1    0    0    0   -1
             region      d   ''   ''   ''   ''   ''   ''   ''   ''   ''    u

    >>> inverted = MultiLocus([(10, 13), (16, 19)], inverted=True)
    >>> inverted.to_position(14)
    Point(position=2, offset=2, region='')
    >>> inverted.to_position(18)
    Point(position=0, offset=0, region='')
    """

    def __init__(
        self,
        locations: list[tuple[int, int]],
        inverted: bool = False,
        length: int | None = None,
    ) -> None:
        """Initialize a MultiLocus object.

        :arg locations: List of half-open intervals, sorted ascending and
            non-overlapping.
        :arg inverted: Orientation.
        :arg length: Length of the reference sequence, None if unknown. The
            last location may end exactly at it.

        :raises ValueError: If the locations are not a non-empty list of
            valid loci, are out of order or overlapping, if the orientation
            is not a boolean, or if the length is not a positive integer the
            last location fits in.
        """
        _check_multi_locus(locations, length)
        if not isinstance(inverted, bool):
            raise ValueError(f'Value {inverted} is not a boolean.')
        self._locations = locations
        self._inverted = inverted
        self._length = length

        self._loci = [Locus(location, inverted) for location in locations]
        self._orientation = -1 if inverted else 1
        self._offsets = _offsets(locations, self._orientation)
        # one-based length of the MultiLocus
        self._end = sum(end - start for start, end in locations)

    def _validate_coord(self, coordinate: int) -> None:
        """Check that the coordinate is within the reference sequence.

        Without a reference length there is no upper bound to check against.
        """
        if self._length is not None:
            _check_coordinate_within_length(coordinate, self._length)

    def _validate_point(self, index: int, position: int, offset: int, region: str) -> None:
        """Check that a point is described from the right side of the loci.

        In the ``'u'`` and ``'d'`` regions the position must be the outermost
        one and the offset must point away from the loci. Elsewhere the offset
        must stay within the gap between two loci that it reaches into, and a
        point on the outer edge of the first or last locus belongs to ``'u'``
        or ``'d'`` instead.

        :arg index: Index of the locus.
        :arg position: Position.
        :arg offset: Offset.
        :arg region: Region.

        :raises ValueError: If the position is not the outermost one for its
            region, the offset has the wrong sign, or it reaches beyond the
            reference sequence.
        :raises IndexError: If the offset reaches beyond the intron.
        """
        if region == 'u':
            if position != 0:
                raise ValueError(f'Position {position} is not at upstream boundary.')
            if offset >= 0:
                raise ValueError(f'Offset {offset} at upstream region should be negative.')
            if self._inverted:
                if (
                    self._length is not None
                    and -offset
                    >= self._length - self._loci[self._direction(0)].boundary[1]
                ):
                    raise ValueError(f'Offset {offset} exceeds upstream region.')
            else:
                if -offset > self._loci[self._direction(0)].boundary[0]:
                    raise ValueError(f'Offset {offset} exceeds upstream region.')

        if region == 'd':
            if position != self._end - 1:
                raise ValueError(f'Position {position} is not at downstream boundary.')
            if offset <= 0:
                raise ValueError(f'Offset {offset} at downstream region should be positive.')
            if not self._inverted:
                if (
                    self._length is not None
                    and offset
                    >= self._length - self._loci[self._direction(-1)].boundary[1]
                ):
                    raise ValueError(f'Offset {offset} exceeds downstream region.')
            else:
                if (
                    offset
                    > self._loci[self._direction(len(self._locations) - 1)].boundary[0]
                ):
                    raise ValueError(f'Offset {offset} exceeds downstream region.')

        if region == '':
            if offset < 0:
                if index == 0 and position == 0:
                    raise ValueError(f'Offset {offset} at the first locus should be in the upstream region.')
                if self._inverted:
                    if (
                        self._direction(index) != len(self._loci) - 1
                        and -offset
                        >= self._loci[self._direction(index - 1)].boundary[0]
                        - self._loci[self._direction(index)].boundary[1]
                    ):
                        raise IndexError(f'Offset {offset} exceeds intron length.')
                else:
                    if (
                        self._direction(index) != 0
                        and -offset
                        >= self._loci[self._direction(index)].boundary[0]
                        - self._loci[self._direction(index - 1)].boundary[1]
                    ):
                        raise IndexError(f'Offset {offset} exceeds intron length.')
            if offset > 0:
                if index == len(self._loci) - 1 and position == self._end - 1:
                    raise ValueError(f'Offset {offset} at the last locus should be in the downstream region.')
                if self._inverted:
                    if (
                        self._direction(index) != 0
                        and offset
                        >= self._loci[self._direction(index)].boundary[0]
                        - self._loci[self._direction(index + 1)].boundary[1]
                    ):
                        raise IndexError(f'Offset {offset} exceeds intron length.')
                else:
                    if (
                        self._direction(index) != len(self._loci) - 1
                        and offset
                        >= self._loci[self._direction(index + 1)].boundary[0]
                        - self._loci[self._direction(index)].boundary[1]
                    ):
                        raise IndexError(f'Offset {offset} exceeds intron length.')

    def _direction(self, index: int) -> int:
        """Convert a locus index between position and coordinate order."""
        if self._inverted:
            return len(self._offsets) - index - 1
        return index

    def _outside(self, coordinate: int) -> int:
        """Calculate the offset relative to this MultiLocus.

        :arg coordinate: Coordinate.

        :returns: Negative: upstream, 0: inside, positive: downstream.
        """
        if coordinate < self._loci[0].boundary[0]:
            return coordinate - self._loci[0].boundary[0]
        if coordinate > self._loci[-1].boundary[1]:
            return coordinate - self._loci[-1].boundary[1]
        return 0

    def to_position(self, coordinate: int) -> Point:
        """Convert a coordinate to a multi locus point dataclass.

        A coordinate in a gap between two loci is always given the nearest
        boundary form, and one outside the loci altogether the ``'u'`` or
        ``'d'`` region.

        :arg coordinate: Zero-based coordinate, non-negative.

        :returns: Multi locus point dataclass.

        :raises ValueError: If the coordinate is not a non-negative integer, or
            lies beyond the reference sequence.
        """
        _check_non_negative_int(coordinate)
        self._validate_coord(coordinate)
        index = _nearest_location(self._locations, coordinate, self._inverted)
        outside = self._orientation * self._outside(coordinate)
        region = 'u' if outside < 0 else 'd' if outside > 0 else ''
        point = self._loci[index].to_position(coordinate)

        return Point(
            position=point.position + self._offsets[self._direction(index)],
            offset=point.offset,
            region=region,
        )

    def to_coordinate(self, point: Point) -> int:
        """Convert a multi locus point dataclass to a coordinate.

        A coordinate in a gap between two loci can be described from either
        flanking locus and both forms are accepted, so converting the result
        back with ``to_position`` does not always give the original point.

        :arg point: Multi locus point dataclass, its position relative to the
            concatenated loci.

        :returns: Coordinate.

        :raises ValueError: If the position is not the outermost one for its
            region, the offset has the wrong sign, or it reaches beyond the
            reference sequence.
        :raises IndexError: If the offset reaches beyond the intron, or the
            position exceeds the length of the loci.
        """
        index = min(
            len(self._offsets), max(0, bisect_right(self._offsets, point.position) - 1)
        )
        self._validate_point(index, point.position, point.offset, point.region)

        if point.region == 'u':
            if self._inverted:
                return self._locations[-1][1] - point.offset - 1
            return self._locations[0][0] + point.offset
        if point.region == 'd':
            if self._inverted:
                return self._locations[0][0] - point.offset
            return self._locations[-1][1] + point.offset - 1

        try:
            return self._loci[self._direction(index)].to_coordinate(
                Point(
                    position=point.position - self._offsets[index],
                    offset=point.offset,
                )
            )

        except ValueError as error:
            if 'Position' in str(error):
                raise ValueError(
                    str(error).replace(
                        str(point.position - self._offsets[index]), str(point.position)
                    )
                ) from error
            raise
        except IndexError as error:
            if 'Position' in str(error):
                raise IndexError(
                    f'Position {point.position} exceeds multi locus length.'
                ) from error
            raise
