def _nearest_boundary(lb: int, rb: int, c: int, p: int) -> int:
    """Find the boundary nearest to `c`. In case of a draw, the parameter `p`
    decides which one is chosen.

    :arg lb: Left boundary.
    :arg rb: Right boundary.
    :arg c: Coordinate (`lb` <= `c` <= `rb`)).
    :arg p: Preference in case of a draw: 0: left, 1: right.

    :returns: Nearest boundary: 0: left, 1: right.
    """
    dl = c - lb + 1
    dr = rb - c

    if dl < dr:
        return 0
    if dl > dr:
        return 1
    return p


def nearest_location(ls: list[tuple[int, int]], c: int, p: int = 0) -> int:
    """Find the location nearest to `c`. In case of a draw, the parameter `p`
    decides which index is chosen.

    :arg ls: Non-empty list of half-open intervals, sorted ascending and
        non-overlapping.
    :arg c: Coordinate.
    :arg p: Preference in case of a draw: 0: left, 1: right.

    :returns: Zero-based index of the nearest location.
    """
    rb = len(ls) - 1
    lb = 0

    while lb <= rb:
        i = (lb + rb) // 2

        if c < ls[i][0]:     # `c` lies before this location.
            rb = i - 1
        elif c >= ls[i][1]:  # `c` lies after this location.
            lb = i + 1
        else:                # `c` lies in this location.
            return i

    if i and c < ls[i][0]:  # `c` lies before this location.
        return i - 1 + _nearest_boundary(ls[i - 1][1], ls[i][0], c, p)
    if i < len(ls) - 1:     # `c` lies after this location.
        return i + _nearest_boundary(ls[i][1], ls[i + 1][0], c, p)

    return i
