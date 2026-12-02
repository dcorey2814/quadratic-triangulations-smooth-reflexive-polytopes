# The checker of STRUCTURAL certificates (proof trees).  A node is a construction applied to its
# `source` facet system; its `children` are the bases or factors the construction reduces to;
# its `witness` holds only the small integral data needed to run the construction again.
# Replaying a node means: run the recognizer of `Recognizers.jl` / `Terminals.jl` / `TypeA.jl` on
# the stored source with the stored witness, require that it produces exactly the stored children
# (equality of canonical facet systems), and require that each child's classification
# (`smooth_reflexive` or `unknown`) is the one the construction justifies.  Then recurse.
#
# What each node proves, given its children:
#   integral_interval, quadratic_polygon   a terminal: the source has a quadratic triangulation
#                                          outright (a lattice interval; a polygon with an
#                                          interior/boundary condition — HPPS Prop. 2.25)
#   known_smooth_reflexive_base            a leaf citing the computation one dimension down
#                                          (allowed only below the cutoff; `Verify.jl` checks that)
#   type_a                                 every facet normal becomes a root e_i − e_j after a
#                                          unimodular change of coordinates (HPPS Thm 3.3)
#   interval_product, cartesian_product    the source is Q × [−1,1] or Q₁ × Q₂; products of
#                                          polytopes with quadratic triangulations have one
#   unit_chimney, unit_chimney_direction   one floor, one ceiling, no walls: the base's quadratic
#                                          triangulation lifts (HPPS Thm 2.8)
#   simplex_fiber                          an iterated chimney over a unimodular-simplex fiber
#   hpps_dlfmr_fallback                    the leaf is a projection certificate (sidecar file),
#                                          replayed by `HPPS.verify_certificate`
# No node stores or materializes the triangulation of its source.

function parse_int_matrix(value)
  rows = [Int.(collect(row)) for row in value]
  isempty(rows) && return zeros(Int, 0, 0)
  reduce(vcat, [reshape(row, 1, :) for row in rows])
end

"""Replay every child in order; the first failure is the report."""
function verify_children(children)
  for child in children
    report = _verify_certificate(child)
    report.passed || return report
  end
  return VerificationReport(true, "children replayed")
end

"""
    _verify_certificate(certificate) -> VerificationReport

Replay one node of a proof tree and, recursively, its children (see the header of this file).
Any exception (a malformed witness, a failing exact computation) is a failed report, never a
crash, so that a batch run records the failure against its certificate.
"""
function _verify_certificate(certificate::PortfolioCertificate)
  system = certificate.source
  method = certificate.method
  witness = certificate.witness
  try
    if method == :integral_interval
      # a 1-dimensional source: the stored lower/upper lattice endpoints must be recomputed exactly
      interval_witness(system) == witness ||
        return VerificationReport(false, "interval witness does not replay")
    elseif method == :quadratic_polygon
      # a 2-dimensional source: vertices, area and boundary points recomputed (HPPS Prop. 2.25)
      polygon_witness(system) == witness ||
        return VerificationReport(false, "polygon witness does not replay")
    elseif method == :known_smooth_reflexive_base
      # the staged assumption: the source must be labelled smooth reflexive, be in distance-one
      # (reflexive) presentation, and lie within the dimension the witness cites;
      # `certificate_respects_cutoff` (called by `verify`) additionally pins that dimension to d − 1
      certificate.source_class == :smooth_reflexive ||
        return VerificationReport(false, "known-base theorem lacks its source classification")
      dimension(system) <= Int(witness["maximum_dimension"]) && all_unit_constants(system) ||
        return VerificationReport(false, "known-base theorem is out of scope")
    elseif method == :type_a
      # the witness is the unimodular matrix; `verify_type_a_map` checks det ±1 and that every
      # transformed normal is a root of A_d
      map = parse_int_matrix(witness["map"])
      verify_type_a_map(system, map) ||
        return VerificationReport(false, "type-A GL map does not send every normal to a root")
    elseif method == :interval_product
      # rerun the recognizer; the recomputed base must equal the stored child exactly
      length(certificate.children) == 1 ||
        return VerificationReport(false, "interval product requires one base")
      reduction = recognize_interval_product(system)
      reduction === nothing && return VerificationReport(false, "interval splitting disappeared")
      child = only(certificate.children)
      child.source == reduction.base ||
        return VerificationReport(false, "interval base differs from replay")
      child.source_class == expected_child_class(certificate.source_class, child.source) ||
        return VerificationReport(false, "interval base classification is invalid")
    elseif method == :cartesian_product
      # the coordinate partition is recomputed from the facet supports; children = factors, in order
      reduction = recognize_cartesian_product(system)
      reduction === nothing && return VerificationReport(false, "product splitting disappeared")
      length(certificate.children) == length(reduction.factors) ||
        return VerificationReport(false, "wrong number of product factors")
      for (child, factor) in zip(certificate.children, reduction.factors)
        child.source == factor || return VerificationReport(false, "product factor differs from replay")
        child.source_class == expected_child_class(certificate.source_class, factor) ||
          return VerificationReport(false, "product factor classification is invalid")
      end
    elseif method == :unit_chimney
      # rerun `unit_coordinate_projection` on the stored coordinate: one facet with coefficient +1,
      # one with −1, zeros elsewhere; the Fourier–Motzkin base must equal the stored child
      length(certificate.children) == 1 ||
        return VerificationReport(false, "unit chimney requires one base")
      coordinate = Int(witness["coordinate"])
      reduction = unit_coordinate_projection(system, coordinate)
      reduction === nothing && return VerificationReport(false, "unit-chimney step disappeared")
      child = only(certificate.children)
      child.source == reduction.target ||
        return VerificationReport(false, "unit-chimney target differs from replay")
      child.source_class == expected_child_class(certificate.source_class, child.source) ||
        return VerificationReport(false, "unit-chimney classification is invalid")
    elseif method == :simplex_fiber
      # the recognizer may return several fibers; the stored base digest selects the one claimed
      length(certificate.children) == 1 ||
        return VerificationReport(false, "simplex fiber requires one base")
      digest = String(witness["base_digest"])
      stored_vertices = get(witness, "source_vertices", nothing)
      vertices = stored_vertices === nothing ? nothing : parse_int_matrix(stored_vertices)
      reductions = recognize_simplex_fibers(system; vertices)
      matching = findfirst(reduction -> system_digest(reduction.base) == digest, reductions)
      matching === nothing && return VerificationReport(false, "simplex-fiber witness disappeared")
      base = reductions[matching].base
      child = only(certificate.children)
      child.source == base || return VerificationReport(false, "simplex-fiber base differs from replay")
      child.source_class == expected_child_class(certificate.source_class, base) ||
        return VerificationReport(false, "simplex-fiber classification is invalid")
    elseif method == :unit_chimney_direction
      # as unit_chimney, after the unimodular change of coordinates that sends the direction to e₁;
      # the direction must also be one the candidate enumeration produces
      length(certificate.children) == 1 ||
        return VerificationReport(false, "direction chimney requires one base")
      direction = Int.(witness["primitive_direction"])
      direction in unit_chimney_directions(system) ||
        return VerificationReport(false, "direction is not a unit-chimney candidate")
      reduction = unit_direction_projection(system, direction)
      reduction === nothing && return VerificationReport(false, "direction chimney disappeared")
      child = only(certificate.children)
      child.source == reduction.target ||
        return VerificationReport(false, "direction-chimney target differs from replay")
      child.source_class == expected_child_class(certificate.source_class, child.source) ||
        return VerificationReport(false, "direction-chimney classification is invalid")
    elseif method == :hpps_dlfmr_fallback
      # the projection certificate of the sidecar file, replayed against the source polytope
      certificate.hpps === nothing &&
        return VerificationReport(false, "fallback certificate is missing")
      report = QT.verify_certificate(integral_oscar_polytope(system), certificate.hpps)
      report.passed || return VerificationReport(false, "HPPS/DLFMR replay failed: $(report.message)")
    else
      return VerificationReport(false, "unknown certificate method $method")
    end
    # every construction above is sound only if its bases/factors have quadratic triangulations:
    # replay the children
    children = verify_children(certificate.children)
    children.passed || return children
    return VerificationReport(true, "$(certificate.identifier) verified by $method")
  catch error
    return VerificationReport(false, sprint(showerror, error, catch_backtrace()))
  end
end

"""Independently replay a portfolio certificate.

Set `audit_source_classification=true` to make Oscar independently check that
the root input labelled `:smooth_reflexive` is a smooth lattice polytope with
primitive distance-one facets.  Large database runs normally bind that
classification to the audited source archive and replay it separately.
"""
function verify_certificate(
  certificate::PortfolioCertificate;
  audit_source_classification::Bool=false,
)
  if audit_source_classification && certificate.source_class == :smooth_reflexive
    try
      P = integral_oscar_polytope(certificate.source)
      all_unit_constants(certificate.source) ||
        return VerificationReport(false, "root is not in distance-one presentation")
      Oscar.is_smooth(P) || return VerificationReport(false, "root is not smooth")
      if certificate.method == :simplex_fiber &&
         get(certificate.witness, "source_vertices", nothing) !== nothing
        stored = sort!([Int.(row) for row in certificate.witness["source_vertices"]])
        actual = sort!([Int.(vertex) for vertex in Oscar.vertices(P)])
        stored == actual || return VerificationReport(false, "stored vertex list is incomplete")
      end
    catch error
      return VerificationReport(false, sprint(showerror, error, catch_backtrace()))
    end
  end
  return _verify_certificate(certificate)
end
