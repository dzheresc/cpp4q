"""Regenerate include/mc4fe/sobol_direction_numbers.hpp from SciPy's copy of the
Joe & Kuo (2008) new-joe-kuo-6.21201 direction numbers.

    python3 -m venv /tmp/v && /tmp/v/bin/pip install scipy
    /tmp/v/bin/python -I tools/gen_sobol_direction_numbers.py [max_dim]
"""
import os
import sys

import numpy as np
import scipy

D = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
d = np.load(os.path.join(os.path.dirname(scipy.__file__), "stats", "_sobol_direction_numbers.npz"))
poly, v = d["poly"][:D], d["vinit"][:D]
out = [
    "// Generated from the Joe & Kuo (2008) 'new-joe-kuo-6.21201' direction numbers",
    "// (as shipped with SciPy). Dimension 0 is the van der Corput sequence in base 2.",
    "// poly[k]: primitive polynomial encoded with leading and trailing 1 bits; degree = bit_width-1.",
    "// minit[k][j]: initial odd integers m_j (j < degree).",
    "#pragma once",
    "#include <array>",
    "#include <cstdint>",
    "namespace mc4fe::qmc::detail {",
    f"inline constexpr unsigned sobol_max_dim = {D};",
    f"inline constexpr std::array<std::uint32_t, {D}> sobol_poly = {{",
    ",".join(str(int(x)) for x in poly) + "};",
    f"inline constexpr std::array<std::array<std::uint16_t, 18>, {D}> sobol_minit = {{{{",
    ",\n".join("{" + ",".join(str(int(x)) for x in row) + "}" for row in v),
    "}};",
    "}  // namespace mc4fe::qmc::detail",
]
path = os.path.join(os.path.dirname(__file__), "..", "include", "mc4fe", "sobol_direction_numbers.hpp")
open(path, "w").write("\n".join(out) + "\n")
