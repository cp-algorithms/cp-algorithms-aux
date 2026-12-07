"""Large release with the library's checkpoints enabled (process CPU time per phase) plus parse/format marks; diagnosis only."""
from prepare import work, store
from quarters import once

s = (work / "large-park-right.cpp").read_text()
s = "#define CP_ALGO_CHECKPOINT 1\n" + s
s = once(s, "    read(a);\n    read(b);\n    if constexpr (plain) {\n", "    cp_algo::checkpoint(\"init\");\n    read(a);\n    read(b);\n    cp_algo::checkpoint(\"parse\");\n    if constexpr (plain) {\n")
s = once(s, "        emit(a.data(), n, false);\n        emit(b.data(), m - 1, true);\n        return;",
         "        cp_algo::checkpoint(\"before format\");\n        emit(a.data(), n, false);\n        emit(b.data(), m - 1, true);\n        cp_algo::checkpoint(\"format\");\n        cp_algo::checkpoint<true>();\n        return;")
store("large-phase-clock", s)
