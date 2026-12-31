using BenchmarkTools
using BPGates: BellMeasure, CNOTPerm
using QEPOptimize: cleanup_two_measurements!

const SUITE = BenchmarkGroup()

SUITE["canonicalization"] = BenchmarkGroup(["canonicalization"])
circuit = [BellMeasure(1, 5), CNOTPerm(1, 2, 3, 4), BellMeasure(3, 1), BellMeasure(3, 1)]
SUITE["canonicalization"]["cleanup_two_measurements!"] =
    @benchmarkable cleanup_two_measurements!(ops, 5) setup=(ops=copy($circuit)) evals=1
