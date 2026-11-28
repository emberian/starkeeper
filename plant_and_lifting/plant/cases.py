"""Physical controls and experiment durations. Time is in Julian years."""

from dataclasses import dataclass

EPOCH = 4.57e9
PERIODS = (100, 1000, 10000, 100000, 300000, 1000000, 3000000, 10000000,
           30000000, 100000000, 300000000)
TAUS = (300000, 3000000, 30000000, 100000000)


@dataclass(frozen=True)
class Case:
    name: str
    kind: str
    channel: str
    duration_yr: float
    dt_max_yr: float
    period_yr: float = 0
    tau_yr: float = 0
    bias: float = 0
    amplitude: float = 0
    control: str = ""
    t0_yr: float = EPOCH
    target_factor: float = 1


def paired(channel, period, suffix="", resolution=40, amplitude_fraction=1):
    # Limit both the rate perturbation and the integrated mass lost over five cycles.
    amp = .05 if channel == "heat" else min(1e-9, .002 / period)
    bias = .2 if channel == "heat" else 1.2 * amp
    name = f"{channel}_{period}{suffix}"
    ctrl = f"{channel}_bias_{period}{suffix}"
    if amplitude_fraction != 1:
        ctrl = f"{channel}_bias_{period}"
    fields = dict(channel=channel, duration_yr=5 * period, dt_max_yr=period / resolution,
                  period_yr=period, bias=bias)
    return ([Case(ctrl, "bias", **fields)] if amplitude_fraction == 1 else []) + [
        Case(name, "sine", **fields, amplitude=amp * amplitude_fraction, control=ctrl)]


def cases():
    # Start with the thermal turnover, short-period limit and longest-period check.
    order = (100, 3000000, 300000000) + tuple(p for p in PERIODS if p not in (100, 3000000, 300000000))
    rows = []
    for p in order:
        if p <= 10000000:
            rows.append(Case(f"flat_{p}", "unforced", "none", p, p / 40, period_yr=p))
        for channel in ("lift", "heat"):
            rows.extend(paired(channel, p))
    for ch, bias, amp in (("heat", .2, .015), ("lift", 6e-11, 5e-11)):
        for shape, duration, width in (("step", 1e8, 0), ("pulse", 8e6, 1e6)):
            name, ctrl = f"{shape}_{ch}", f"{shape}_{ch}_bias"
            dt = 2.5e5 if shape == "step" else 2.5e4
            field = dict(channel=ch, duration_yr=duration, dt_max_yr=dt, period_yr=width, bias=bias)
            rows.append(Case(ctrl, "bias", **field))
            rows.append(Case(name, shape, **field, amplitude=amp, control=ctrl))
    for tau in TAUS:
        rows.append(Case(f"feedback_{tau}", "feedback", "lift", max(5e7, 6*tau),
                         min(2e6, tau/12), tau_yr=tau, bias=2e-11, target_factor=.998))
    rows.extend(paired("lift", 3000000, "_ref80", resolution=80))
    rows.extend(paired("lift", 3000000, "_half", amplitude_fraction=.5))
    return rows
