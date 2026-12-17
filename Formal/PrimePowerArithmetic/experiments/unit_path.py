"""Recover an integer interval from one bit per unordered pair. See Window.md.

The oracle far(x, y) reports whether the absolute gap exceeds one.
Only identifiers and the oracle enter recover_path. The optional errors
parameter bounds the number of wrong pairs incident on any one identifier.
Each integer must have at least 2*errors+1 identifiers.
"""
from collections.abc import Callable, Hashable, Iterable
from typing import TypeVar

ID = TypeVar("ID", bound=Hashable)


def _indices(mask: int):
    """Indices of set bits in increasing order."""
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def _classes(near: list[int], errors: int) -> list[int]:
    """Partition row indices into classes, with each class encoded as a mask."""
    all_ids = (1 << len(near)) - 1
    remaining = all_ids
    # In a three-value interval only the middle class sees everybody.
    middle = sum(1 << i for i, row in enumerate(near)
                 if (all_ids ^ row).bit_count() <= errors)
    groups = []
    if middle:
        groups.append(middle)
        remaining ^= middle

    while remaining:
        component = pending = remaining & -remaining
        remaining ^= pending
        while pending:
            bit = pending & -pending
            pending ^= bit
            row = near[bit.bit_length() - 1]
            for j in _indices(remaining):
                if (row ^ near[j]).bit_count() <= 2 * errors:
                    remaining ^= 1 << j
                    component |= 1 << j
                    pending |= 1 << j

        # Possible merge of an endpoint and its neighbor. Only the endpoint
        # sees at most 'errors' other identifiers outside the component.
        if not middle:
            outside = all_ids ^ component
            endpoint = sum(1 << i for i in _indices(component)
                           if (near[i] & outside).bit_count() <= errors)
            if endpoint:
                groups.append(endpoint)
                component ^= endpoint
        if component:
            groups.append(component)
    return groups


def _path(near: list[int], errors: int) -> list[int]:
    """Order classes and certify the proposed path against all the rows."""
    groups = _classes(near, errors)
    if len(groups) < 3 or any(g.bit_count() <= 2 * errors for g in groups):
        raise ValueError("Need at least three classes, each larger than twice the error budget")

    # One representative per class suffices to test for adjacency.
    graph = {g: set() for g in groups}
    for i, g in enumerate(groups):
        row = near[next(_indices(g))]
        for h in groups[:i]:
            if (row & h).bit_count() > errors:
                graph[g].add(h)
                graph[h].add(g)
    ends = [g for g in groups if len(graph[g]) == 1]
    if len(ends) != 2 or any(len(ns) not in (1, 2) for ns in graph.values()):
        raise ValueError("Recovered classes do not form a path")

    order = [ends[0]]
    previous = 0
    while True:
        choices = graph[order[-1]] - {previous}
        if not choices:
            break
        previous = order[-1]
        order.append(next(iter(choices)))
    if len(order) != len(groups):
        raise ValueError("Disconnected quotient")

    for group in order:
        expected = group
        for h in graph[group]:
            expected |= h
        if any((near[i] ^ expected).bit_count() > errors for i in _indices(group)):
            raise ValueError("Path exceeds the row error budget")
    return order


def recover_path(points: Iterable[ID], far: Callable[[ID, ID], bool | int],
                 *, errors: int = 0) -> tuple[frozenset[ID], ...]:
    """Return the ordered classes of aliases, up to reversal.

    The oracle is called once per distinct unordered pair of identifiers.
    Reject inputs having no path realization with the promised redundancy.
    """
    ids = tuple(points)
    if type(errors) is not int or errors < 0:
        raise ValueError("errors must be a nonnegative integer")
    if len(set(ids)) != len(ids):
        raise ValueError("Identifiers must be distinct even when values repeat")
    near = [1 << i for i in range(len(ids))]
    for i, x in enumerate(ids):
        for j in range(i):
            value = far(ids[j], x)
            if value not in (0, 1):
                raise ValueError("Expected one bit per pair")
            if not value:
                near[i] |= 1 << j
                near[j] |= 1 << i
    return tuple(frozenset(ids[i] for i in _indices(g)) for g in _path(near, errors))


def decode(points: Iterable[ID], far: Callable[[ID, ID], bool | int],
           origin: ID, unit: ID, *, errors: int = 0) -> dict[ID, int]:
    """Calibrate coordinates from marked identifiers representing 0 and 1."""
    path = recover_path(points, far, errors=errors)
    positions = {x: i for i, group in enumerate(path) for x in group}
    if origin not in positions or unit not in positions:
        raise ValueError("Both marked identifiers must be present")
    offset = positions[origin]
    direction = positions[unit] - offset
    if abs(direction) != 1:
        raise ValueError("Marks must belong to neighboring classes")
    return {x: direction * (i - offset) for x, i in positions.items()}


def walk_distinct(points: Iterable[ID], far: Callable[[ID, ID], bool | int],
                  origin: ID, unit: ID) -> tuple[ID, ...]:
    """Fewer queries under the promise of one ID per value in [0,n−1], no noise.

    The last remaining candidate can be taken without querying it.
    This promise-based routine does not certify the supplied table.
    """
    remaining = dict.fromkeys(points)
    if origin == unit or origin not in remaining or unit not in remaining:
        raise ValueError("Distinct marked identifiers required")
    del remaining[origin], remaining[unit]
    order = [origin, unit]
    while remaining:
        for candidate in remaining:
            if candidate == next(reversed(remaining)) or not far(order[-1], candidate):
                break
        order.append(candidate)
        del remaining[candidate]
    return tuple(order)
