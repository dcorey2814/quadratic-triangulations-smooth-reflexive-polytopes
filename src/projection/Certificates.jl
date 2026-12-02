# The checker of PROJECTION certificates.  A certificate records: a unimodular change of
# coordinates B (so that the chain can be a plain sequence of coordinate deletions), one step per
# deleted coordinate with the facets/vertices/walls of the state before and after it and the
# arrangement audit, the composite lattice map with an integer right inverse, and the terminal
# (all lattice points of the last state, a triangulation, integer heights, the carried walls).
# `verify_certificate` below rebuilds every one of these from the input polytope and compares;
# the theorem it then invokes (paper Theorem 2.1 = HPPS Thm 2.10, iterated) needs exactly:
# admissibility of every deleted coordinate, lattice cells at every step, and a quadratic
# triangulation of the terminal refining the carried walls.

identity_matrix(n::Int) = [Int(row == column) for row in 1:n, column in 1:n]

same_snapshot(first::StateSnapshot, second::StateSnapshot) =
  first.facets == second.facets && first.vertices == second.vertices && first.walls == second.walls

same_audit(first::ArrangementAudit, second::ArrangementAudit) =
  first.integral == second.integral &&
  first.vertices == second.vertices &&
  first.fractional_witness == second.fractional_witness

function build_certificate(
  P::Polyhedron,
  identifier::String,
  normalization_kind::Symbol,
  normalization::Matrix{Int},
  initial::ProjectionState,
  coordinates::Vector{Int},
  terminal::TerminalCertificate;
  max_combinations::Union{Nothing,Int}=nothing,
)::HPPSCertificate
  state = initial
  steps = ProjectionStepCertificate[]
  current_map = copy(normalization)
  remaining_labels = collect(1:ambient_dim(P))
  removed_labels = Int[]

  for coordinate in coordinates
    source = snapshot(state)
    target, audit = project_state(state, coordinate; max_combinations)
    audit.integral || error("a search path failed exact certificate replay")
    push!(steps, ProjectionStepCertificate(coordinate, source, snapshot(target), audit))
    push!(removed_labels, remaining_labels[coordinate])
    deleteat!(remaining_labels, coordinate)
    current_map = current_map[[index for index in axes(current_map, 1) if index != coordinate], :]
    state = target
  end

  canonical_walls(terminal.walls) == canonical_walls(state.walls) ||
    error("terminal walls differ from the carried walls")
  inverse = integer_inverse(normalization)
  right_inverse = inverse[:, remaining_labels]
  kernel_basis = inverse[:, removed_labels]
  current_map * right_inverse == identity_matrix(size(current_map, 1)) ||
    error("the projected lattice map has no recorded integer right inverse")

  transform_polytope(P, current_map) == state.polytope ||
    error("the composite map does not reproduce the terminal polytope")

  return HPPSCertificate(
    identifier, normalization_kind, normalization, inverse, current_map,
    right_inverse, kernel_basis, steps, terminal,
  )
end

"""
Assemble a certificate from projection steps already computed by the search.

This avoids a redundant third construction of the chain.  `prove` still calls
`verify_certificate` afterwards, so acceptance is based on one fully
independent exact replay of the assembled data.
"""
function assemble_certificate(
  P::Polyhedron,
  identifier::String,
  normalization_kind::Symbol,
  normalization::Matrix{Int},
  steps::Vector{ProjectionStepCertificate},
  terminal_state::ProjectionState,
  terminal::TerminalCertificate,
)::HPPSCertificate
  current_map = copy(normalization)
  remaining_labels = collect(1:ambient_dim(P))
  removed_labels = Int[]
  for step in steps
    coordinate = step.deleted_coordinate
    push!(removed_labels, remaining_labels[coordinate])
    deleteat!(remaining_labels, coordinate)
    current_map = current_map[
      [index for index in axes(current_map, 1) if index != coordinate], :
    ]
  end

  canonical_walls(terminal.walls) == canonical_walls(terminal_state.walls) ||
    error("terminal walls differ from the carried walls")
  inverse = integer_inverse(normalization)
  right_inverse = inverse[:, remaining_labels]
  kernel_basis = inverse[:, removed_labels]
  current_map * right_inverse == identity_matrix(size(current_map, 1)) ||
    error("the projected lattice map has no recorded integer right inverse")

  return HPPSCertificate(
    identifier, normalization_kind, normalization, inverse, current_map,
    right_inverse, kernel_basis, steps, terminal,
  )
end

function require(condition::Bool, message::String)
  condition || throw(ArgumentError(message))
end

"""
    verify_certificate(P, certificate; terminal_check=:criterion)

Independently replay every unimodular coordinate change, codimension-one
projection, carried wall, arrangement vertex, lattice map, and terminal
triangulation in a positive certificate.

The terminal is checked by the criterion of `Direct.jl` (Proposition
Proposition 3.6: the stored simplices are exactly the maximal cliques of
their 1-skeleton, each unimodular, as many as the normalized volume, strict
lower facets for the stored heights, no edge across a carried wall).
`terminal_check=:oscar` uses the older `audit_terminal` (Oscar's
`subdivision_of_points` and `minimal_nonfaces`) instead; `:both` runs both.
"""
function verify_certificate(
  P::Polyhedron, certificate::HPPSCertificate;
  max_combinations::Union{Nothing,Int}=nothing,
  terminal_check::Symbol=:criterion,
)::VerificationReport
  terminal_check in (:criterion, :oscar, :both) ||
    throw(ArgumentError("terminal_check must be :criterion, :oscar or :both"))
  try
    validate_lattice_polytope(P)                      # bounded, full-dimensional, integral vertices
    d = ambient_dim(P)
    # (1) the change of coordinates y = B x is unimodular, and its stored inverse is right
    B = certificate.normalization
    require(size(B) == (d, d), "normalization has the wrong size")
    require(abs(Int(det(matrix(ZZ, B)))) == 1, "normalization is not unimodular")
    require(integer_inverse(B) == certificate.normalization_inverse,
            "stored inverse normalization is wrong")

    state = ProjectionState(transform_polytope(P, B), IntRow[])
    current_map = copy(B)
    remaining_labels = collect(1:d)
    removed_labels = Int[]
    # (2) every step: the state we reached is the stored source; the deleted coordinate is
    #     admissible for that state's facets AND carried walls (Prop. 2.2); the
    #     projection, the push-forward walls and the arrangement vertices are recomputed exactly
    #     and must be integral (lattice cells, the test of Section 2.2) and equal to the stored
    #     target and audit
    for stored in certificate.steps
      require(same_snapshot(snapshot(state), stored.source),
              "a projection step has the wrong source")
      coordinate = stored.deleted_coordinate
      require(coordinate in valid_projection_coordinates(state),
              "a stored coordinate is not HPPS-admissible")
      target, audit = project_state(state, coordinate; max_combinations)
      require(audit.integral, "a projected subdivision has a fractional vertex")
      require(same_audit(audit, stored.arrangement),
              "a stored arrangement audit does not match exact replay")
      require(same_snapshot(snapshot(target), stored.target),
              "a projection step has the wrong target")
      push!(removed_labels, remaining_labels[coordinate])
      deleteat!(remaining_labels, coordinate)
      current_map = current_map[
        [index for index in axes(current_map, 1) if index != coordinate], :
      ]
      state = target
    end

    # (3) the composite lattice map P → terminal, its integer right inverse (lattice surjectivity)
    #     and kernel basis are the stored ones, and it maps P onto the terminal polytope
    require(current_map == certificate.projection, "stored composite projection is wrong")
    require(transform_polytope(P, current_map) == state.polytope,
            "the composite map does not reproduce the terminal polytope")
    expected_right_inverse = certificate.normalization_inverse[:, remaining_labels]
    require(expected_right_inverse == certificate.right_inverse,
            "stored integer right inverse is wrong")
    require(current_map * certificate.right_inverse == identity_matrix(size(current_map, 1)),
            "projection is not certified lattice-surjective")
    require(certificate.normalization_inverse[:, removed_labels] == certificate.kernel_basis,
            "stored kernel basis is wrong")

    # (4) the terminal: its points are ALL lattice points of the last state (Oscar), its walls are
    #     the carried walls, its volume is the normalized volume (Oscar); then the triangulation
    #     is checked by the criterion (`Direct.jl`) — or by Oscar's subdivision, or both
    terminal = certificate.terminal
    require(terminal.points == sorted_lattice_points(state.polytope),
            "terminal points are not the complete lattice-point set")
    require(canonical_walls(terminal.walls) == canonical_walls(state.walls),
            "terminal walls are not the carried walls")
    expected_volume = Int(normalized_volume(state.polytope))
    require(terminal.normalized_volume == expected_volume,
            "stored terminal volume is wrong")
    detail = ""
    if terminal_check in (:criterion, :both)
      result = terminal_criterion(
        terminal.points, terminal.heights;
        simplices=terminal.maximal_simplices,
        walls=canonical_walls(state.walls), expected_volume,
      )
      require(result.passed, "terminal criterion failed: " * result.message)
      detail = "; terminal: " * result.message
    end
    if terminal_check in (:oscar, :both)
      audit = audit_terminal(
        state, terminal.points, terminal.maximal_simplices, terminal.heights,
      )
      require(audit.success,
              "terminal data is not a regular unimodular flag wall-compatible triangulation")
    end
    return VerificationReport(
      true,
      "exact replay proves existence by HPPS Theorems 2.8 and 2.10" * detail,
    )
  catch error
    return VerificationReport(false, sprint(showerror, error))
  end
end
