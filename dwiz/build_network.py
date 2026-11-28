"""Generate the disc's JINA REACLIB + free-nucleon weak-rate network."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import pynucastro as pyna
from pynucastro.rates.tabular_rate import TabularWeakRate

# Include both sides of the early rp waiting points and intermediate (alpha,p)
# bridges in the alpha chain. A=56 is an explicit truncation of the rp flow.
NUCLEI = """
n p d t he3 he4 he6 li7 be7 b8 b11 c12 c13 n13 n14 n15
o14 o15 o16 o17 o18 f17 f18 f19 ne18 ne19 ne20 ne21 ne22 na20 na21 na22 na23
mg22 mg23 mg24 mg25 mg26 al24 al25 al26 al27 si26 si27 si28 si29 si30
p27 p28 p29 p30 p31 s29 s30 s31 s32 s33 s34 cl32 cl33 cl34 cl35
ar33 ar34 ar35 ar36 ar37 ar38 k35 k36 k37 k38 k39 ca38 ca39 ca40
sc43 ti44 v47 cr48 mn51 fe52 fe54 fe55 fe56 co55 co56 ni56
""".split()


# Fill the proton-rich diagonal beyond Ca-40. These links distinguish an
# accumulation on a closed shell from an artificial missing Sc-41 bridge.
RP_BRIDGES = """
ca41 ca42 ca43 ca44 sc41 sc42 sc44 sc45
ti42 ti43 ti45 ti46 ti47 ti48 v43 v44 v45 v46 v48 v49
cr44 cr45 cr46 cr47 cr49 cr50 cr51 cr52 mn46 mn47 mn48 mn49 mn50 mn52 mn53
fe48 fe49 fe50 fe51 fe53 co50 co51 co52 co53 co54 ni52 ni53 ni54 ni55
""".split()


def skip_zero_mass_action_derivatives(net):
    # SymPy's mass-action expression depends only on the reactant abundances.
    # Thread the known zeros past symbolic differentiation. The network still
    # applies its separate tabular and rate-coefficient derivative terms.
    differentiate = net.symbol_rates.jacobian_term_symbol

    def term(rate, row_nucleus, col_nucleus):
        if col_nucleus not in rate.reactants or col_nucleus in rate.not_in_ydot_term:
            return 0.0, True
        return differentiate(rate, row_nucleus, col_nucleus)

    net.symbol_rates.jacobian_term_symbol = term


def write_sources(directory, *, rp_bridges=False):
    directory.mkdir(parents=True, exist_ok=True)
    rates = pyna.ReacLibLibrary().linking_nuclei(
        NUCLEI + (RP_BRIDGES if rp_bridges else []), with_reverse=True
    )
    weak = [
        TabularWeakRate(name)
        for name in ("langanke-p-n_electroncapture.dat", "langanke-n-p_betadecay.dat")
    ]
    for rate in weak:
        original = rates.get_rate_by_nuclei(rate.reactants, rate.products)
        if original:
            rates.remove_rate(original)
        rates.add_rate(rate)
    net = pyna.SimpleCxxNetwork(libraries=[rates], do_screening=False)
    print(f"Generating {len(net.unique_nuclei)} species, {len(net.get_rates())} rates", flush=True)
    skip_zero_mass_action_derivatives(net)
    net.write_network(odir=directory)
    metadata = [
        {"name": n.short_spec_name.capitalize(), "A": n.A, "Z": n.Z} for n in net.unique_nuclei
    ]
    (directory / "species.json").write_text(json.dumps(metadata))
    # The generated SymPy Jacobian treats explicit Ye weights in REACLIB
    # (pep etc.) as constant. Generate their missing rank-one derivative
    # using the same RHS and the exact same rate constants.
    ye_rates = [r for r in net.reaclib_rates if r.use_ye_weighting]
    selects = [
        f"subset(Rates::k_{r.fname}) = rates.screened_rates(Rates::k_{r.fname});" for r in ye_rates
    ]
    (directory / "ye_weighted.inc").write_text("\n".join(selects))
    (directory / "reactions.txt").write_text("\n".join(r.fname for r in net.get_rates()))


def compiler_command(directory, optimize=True):
    wrapper = Path(__file__).resolve().with_name("network_wrapper.cpp")
    return [
        "c++",
        "-std=c++20",
        "-O1" if optimize else "-O0",
        "-fPIC",
        "-shared",
        "-I",
        str(directory),
        str(wrapper),
        "-o",
        str(directory / "network.so"),
    ]


def build(directory, *, rp_bridges=False):
    write_sources(directory, rp_bridges=rp_bridges)
    subprocess.run(compiler_command(directory), check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--rp-bridges", action="store_true")
    parser.add_argument(
        "--compile-only", action="store_true", help="Reuse previously generated headers"
    )
    parser.add_argument("--no-optimize", action="store_true", help="Lower compiler memory use")
    args = parser.parse_args()
    directory = args.directory.resolve()
    if not args.compile_only:
        write_sources(directory, rp_bridges=args.rp_bridges)
    # Replace Python so the compiler does not overlap the generator's heap.
    cmd = compiler_command(directory, optimize=not args.no_optimize)
    os.execvp(cmd[0], cmd)
