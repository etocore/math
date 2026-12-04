#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if ! command -v lake >/dev/null 2>&1; then
  echo 'BLOCKED: lake not installed. Install Elan and the pinned Lean toolchain.' >&2
  exit 127
fi
if grep -En '\b(sorry|admit|sorryAx|native_decide)\b|^[[:space:]]*axiom\b' BranchingProgramCore.lean StructuralPaths.lean SingleCut.lean PositiveException.lean QuadraticRectangle.lean GraphQuadratic.lean QuadraticDensity.lean ComplementaryRank.lean MaskedQuadratic.lean PivotRank.lean RankSizedMinor.lean WeightedVolume.lean GraphCutRank.lean SpectralMixing.lean EigenvalueBridge.lean LPSFamily.lean; then
  echo 'Forbidden proof shortcut in source.' >&2
  exit 1
fi
lake --version
lake build
lake env lean Audit.lean | tee axioms.log
python3 check_axioms.py axioms.log
