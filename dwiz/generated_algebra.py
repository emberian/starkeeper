"""Evaluate the scalar polynomials emitted by pynucastro 3.2 SimpleCxxNetwork.

The generator's unscreened REACLIB expressions, weak tables, RHS and symbolic
Jacobian are the inputs. Indexed arrays allow evaluation without compiling a
large translation unit. The parser accepts only the operations emitted here.
"""
import ast
from functools import lru_cache
import json
import re

import numpy as np


def polynomial(node):
    """Expand an already-differentiated expression into coefficient/factor terms."""
    if isinstance(node, ast.Constant):
        return [(float(node.value), ())]
    if isinstance(node, ast.Name):
        return [(1.0, (node.id,))]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        sign = -1 if isinstance(node.op, ast.USub) else 1
        return [(sign * a, v) for a, v in polynomial(node.operand)]
    if isinstance(node, ast.Call) and node.func.id == "pow":
        (a, v), = polynomial(node.args[0])
        power = node.args[1].value
        if isinstance(power, int) and power >= 0:
            return [(a**power, v * power)]
    if isinstance(node, ast.BinOp):
        lhs, rhs = polynomial(node.left), polynomial(node.right)
        if isinstance(node.op, ast.Add):
            return lhs + rhs
        if isinstance(node.op, ast.Sub):
            return lhs + [(-a, v) for a, v in rhs]
        if isinstance(node.op, ast.Mult):
            return [(a*b, u+v) for a, u in lhs for b, v in rhs]
        if isinstance(node.op, ast.Div) and len(rhs) == 1 and not rhs[0][1]:
            return [(a / rhs[0][0], u) for a, u in lhs]
    raise ValueError(ast.dump(node))


def parse(expression):
    source = " ".join(expression.split()).replace("std::", "").replace("state.", "")
    source = re.sub(r"screened_rates\((k_\w+)\)|Y\((\w+)\)", lambda m: m[1] or m[2], source)
    return polynomial(ast.parse(source, mode="eval").body)


class Products:
    def __init__(self, equations, species, reactions):
        index = {"rho": 1, "y_e": 2, **{n: i + 3 for n, i in species.items()}}
        factors, destinations, rates, coefficients = [], [], [], []
        for destination, expression in equations:
            for c, terms in parse(expression):
                rate, = [reactions[t[2:]] for t in terms if t.startswith("k_")]
                factors.append([index[t] for t in terms if not t.startswith("k_")])
                destinations.append(destination)
                rates.append(rate)
                coefficients.append(c)
        self.destinations = np.array(destinations)
        self.rates = np.array(rates)
        self.coefficients = np.array(coefficients)
        degree = max(map(len, factors))
        # Slot zero equals one, padding products of lower degree.
        self.factors = np.array([v + [0] * (degree-len(v)) for v in factors]).T.copy()

    def evaluate(self, state, rates, size):
        weights = self.coefficients * rates[self.rates]
        for index in self.factors:
            weights *= state[index]
        return np.bincount(self.destinations, weights, minlength=size)


class Algebra:
    def __init__(self, directory):
        metadata = json.loads((directory / "species.json").read_text())
        species = {row["name"]: i for i, row in enumerate(metadata)}
        self.z = np.array([row["Z"] for row in metadata])
        names = (directory / "reactions.txt").read_text().splitlines()
        reactions = {name: i for i, name in enumerate(names)}
        self.nrates = len(names)
        self.proton, self.neutron = species["H1"], species["N"]
        rhs = (directory / "actual_rhs.H").read_text()
        rhs_equations = re.findall(r"^    ydot_nuc\((\w+)\)\s*=([^;]+);", rhs, re.M)
        jac_equations = re.findall(r"^    scratch = ([^;]+);\s+jac.set\((\w+), (\w+), scratch\);", rhs, re.M)
        assert len(rhs_equations) == len(species)
        assert len(jac_equations) == rhs.count("    scratch = ")
        self.rhs = Products(((species[n], e) for n, e in rhs_equations), species, reactions)
        self.jac = Products(((species[i]*len(species)+species[j], e) for e, i, j in jac_equations), species, reactions)

        rate_source = (directory / "reaclib_rates.H").read_text()
        functions = re.findall(r"    void rate_(\w+)\([^\n]+?\) \{(.*?)^    }", rate_source, re.M | re.S)
        factor_names = ["T9i", "T913i", "T913", "T9", "T953", "lnT9"]
        coefficients, rate_indices = [], []
        for name, body in functions:
            expressions = re.findall(r"^        ln_set_rate = (?!std::)([^;]+);", body, re.M)
            assert len(expressions) == body.count("set_rate = std::exp")
            for expression in expressions:
                values = np.zeros(7)
                for c, terms in parse(expression.replace("tfactors.", "")):
                    values[0 if not terms else 1 + factor_names.index(terms[0])] += c
                    assert len(terms) <= 1
                coefficients.append(values)
                rate_indices.append(reactions[name])
        self.coeff, self.rate_indices = np.array(coefficients), np.array(rate_indices)
        self.explicit_ye = [reactions[n] for n in re.findall(r"subset\(Rates::k_(\w+)\)", (directory/"ye_weighted.inc").read_text())]

        source = re.sub(r"//[^\n]*", "", (directory / "table_rates.H").read_text())
        def column(prefix, name):
            contents = re.search(rf"j_{prefix}_{name}\s*\{{([^}}]+)\}}", source)[1]
            return np.fromstring(contents.strip().strip(","), sep=",")
        self.weak = []
        for prefix, name in (("p_n", "p_to_n_electron_capture_weaktab"), ("n_p", "n_to_p_beta_neg_weaktab")):
            d, t, data = (column(prefix, field) for field in ("rhoy", "temp", "data"))
            self.weak.append((reactions[name], d, t, data.reshape(-1, len(d), len(t))[0]))
        assert len(functions) + len(self.weak) == self.nrates

    @lru_cache(maxsize=4)
    def strong(self, temp):
        t = temp/1e9
        c = np.cbrt(t)
        factors = np.array([1, 1/t, 1/c, c, t, t*(c*c), np.log(t)])
        # Keep the summation in the same order as SimpleCxxNetwork.
        exponent = self.coeff[:, 0].copy()
        for i in range(1, 7):
            exponent += self.coeff[:, i] * factors[i]
        values = np.exp(np.maximum(exponent, -230.0))
        return np.bincount(self.rate_indices, values, minlength=self.nrates)

    def evaluate(self, jac, y, rho, temp):
        ye = self.z @ y
        state = np.r_[1., rho, ye, y]
        rates = self.strong(temp).copy()
        lrho, lt = np.log10(rho*ye), np.log10(temp)
        slopes = []
        for index, d, t, grid in self.weak:
            i = np.searchsorted(d, lrho, side="right").clip(1, len(d)-1)-1
            j = np.searchsorted(t, lt, side="right").clip(1, len(t)-1)-1
            u = (np.clip(lrho, d[i], d[i+1])-d[i])/(d[i+1]-d[i])
            v = (np.clip(lt, t[j], t[j+1])-t[j])/(t[j+1]-t[j])
            base = grid[i,j]
            delta_d, delta_t = grid[i+1,j]-base, grid[i,j+1]-base
            mixed = grid[i+1,j+1]-grid[i+1,j]-grid[i,j+1]+base
            rates[index] = 10**(mixed*u*v+delta_d*u+delta_t*v+base)
            slopes.append(rates[index]*(delta_d+mixed*v)/((d[i+1]-d[i])*ye) if d[0] <= lrho <= d[-1] else 0.0)
        n = len(y)
        if not jac:
            return self.rhs.evaluate(state, rates, n)
        matrix = self.jac.evaluate(state, rates, n*n).reshape(n, n)
        # Add both the generated weak-table d(lambda)/dYe and the explicit
        # REACLIB-Ye derivative implemented in network_wrapper.cpp.
        subset = np.zeros_like(rates)
        subset[self.explicit_ye] = rates[self.explicit_ye]
        state[2] = 1.
        extra = self.rhs.evaluate(state, subset, n)
        dweak = y[self.proton]*slopes[0] - y[self.neutron]*slopes[1]
        extra[self.proton] -= dweak
        extra[self.neutron] += dweak
        return matrix + np.outer(extra, self.z)
