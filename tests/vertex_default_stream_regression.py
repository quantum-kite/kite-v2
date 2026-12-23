"""A Vertex created without an operator list must start empty and stay its own.

`Vertex.__init__` used to declare `stream_ = []`. A list written as a default
argument is built once, when the `def` runs, so every Vertex created without one
shared it: the second vertex was born holding the first one's operators, and
`add_operator` on either appended to both.

Why that mattered beyond tidiness. The two vertices of a `custom_two` are A and
B of Tr[T_n A T_m B]. Contaminating B with A's terms changes the operator whose
trace KITE computes, with no error anywhere -- and the parity guard in
`_count_velocity_operators`, which would be the one thing placed to notice,
only fires when the mixed terms have *different* velocity counts. Two vertices
built as "vx" and "vy" both count 1, so the guard stays silent and the run
completes on the wrong operator.

The ordering in these tests is the point, not an accident: the second vertex is
created *after* the first is mutated. Creating both and only then mutating would
pass against the defect too, because the shared list is still empty at
construction time. A test written that way would have been green throughout.
"""
import pytest

from kite.custom import Vertex


def test_a_vertex_created_after_another_was_filled_starts_empty():
    first = Vertex(256)
    first.add_operator(1.0, "vx")

    second = Vertex(512)

    assert second.stream == [], (
        "a freshly created Vertex carries another Vertex's operators: "
        f"{second.stream!r}. The default argument is shared."
    )


def test_two_vertices_do_not_share_one_list():
    first = Vertex(256)
    first.add_operator(1.0, "vx")
    second = Vertex(512)

    assert second.stream is not first.stream, (
        "two Vertex instances are backed by the same list object"
    )

    second.add_operator(1.0, "vy")

    assert first.stream == [[1.0, "vx"]], (
        f"mutating one Vertex changed another: {first.stream!r}"
    )


def test_an_explicit_list_is_still_the_caller_s_own_list():
    """The fix must not change the path every shipped example uses.

    `examples/kane_mele_spin_hall.py` and friends pass the operator list to the
    constructor. That list is deliberately kept by reference -- callers build it
    up outside and hand it over -- so this pins the behaviour the fix had to
    leave alone.
    """
    terms = [[0.5, "vx.l0"], [0.5, "l0.vx"]]
    vertex = Vertex(256, terms)

    assert vertex.stream is terms
    assert vertex.stream == [[0.5, "vx.l0"], [0.5, "l0.vx"]]


@pytest.mark.parametrize("moment", [1, 256, 1024])
def test_the_moment_count_is_kept_whatever_the_stream(moment):
    assert Vertex(moment).moment == moment
    assert Vertex(moment, [[1.0, "vx"]]).moment == moment
