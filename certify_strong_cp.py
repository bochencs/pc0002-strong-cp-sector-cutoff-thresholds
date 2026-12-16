"""Offline exact checks and 70-digit diagnostics for the adjacent-cutoff theorem."""

import json
from fractions import Fraction
from math import comb
from pathlib import Path

import sympy as sp
from mpmath import mp


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def symbolic_checks():
    density, slope, angle, ratio = sp.symbols("density slope angle ratio", real=True)
    phase = sp.cos(angle) + sp.I * sp.sin(angle)
    for order in range(3):
        amplitude = (-slope + sp.I * density) ** order
        rows = []
        for offset in range(2):
            factor = sp.expand_complex(amplitude * (ratio * phase) ** offset)
            rows.append([sp.re(factor), -sp.im(factor)])
        expected = -ratio * sp.sin(angle) * (slope**2 + density**2) ** order
        require(sp.expand(sp.Matrix(rows).det() - expected) == 0, "phase determinant")

    require(sp.Matrix([[1, 0], [-slope, -density]]).det() == -density, "single edge")
    kernel = 1 / (1 - ratio)
    for moment in (ratio / (1 - ratio)**2, ratio * (1 + ratio) / (1 - ratio)**3):
        kernel = ratio * sp.diff(kernel, ratio)
        require(sp.cancel(kernel - moment) == 0, "geometric moments")
    volume, charge = sp.symbols("volume charge", positive=True)
    full = sp.Function("full")(angle)
    remainder = sp.Function("remainder")(angle)
    truncated = full * (1 - remainder)
    difference = (truncated.diff(angle) / truncated - full.diff(angle) / full) / volume
    correction = remainder.diff(angle) / (1 - remainder)
    require(sp.cancel(difference + correction / volume) == 0, "response difference")
    require(sp.cancel(volume * difference.diff(angle) + correction**2
                      + remainder.diff(angle, 2) / (1 - remainder)) == 0, "curvature difference")
    mode = sp.exp(sp.I * charge * angle) / full
    log_slope = sp.diff(full, angle) / (volume * full)
    multiplier = sp.I * charge / volume - log_slope
    require(sp.simplify(sp.diff(mode, angle, 2) / (mode * volume**2)
                        - multiplier**2 + sp.diff(log_slope, angle) / volume) == 0,
            "second normalized derivative")
    rate = (1 + density) * sp.log(1 + density) + (1 - density) * sp.log(1 - density)
    require(sp.simplify(sp.diff(rate, density, 2) - 2 / (1 - density**2)) == 0,
            "binomial curvature")
    for numerator, denominator, sign in [(3, 4, -1), (4, 5, 1)]:
        power = ((denominator + numerator) ** (denominator + numerator)
                 * (denominator - numerator) ** (denominator - numerator))
        require(sign * (power - (2 * denominator**2) ** denominator) > 0,
                "critical density bracket at pi/2")


def jets(volume, cutoff):
    value = first = second = 0
    for charge in range(-cutoff, cutoff + 1):
        weight = comb(2 * volume, volume + charge)
        cosine = (1, 0, -1, 0)[charge % 4]
        sine = (0, 1, 0, -1)[charge % 4]
        value += weight * cosine
        first -= weight * charge * sine
        second -= weight * charge**2 * cosine
    return value, first, second


def check_binomial():
    for volume in range(1, 81):
        full = 2**volume
        require(jets(volume, volume) == (full, -volume * full, volume * (volume - 1) * full),
                "full Fourier jets")
        for cutoff in range(volume):
            change = tuple(after - before for after, before in
                           zip(jets(volume, cutoff + 1), jets(volume, cutoff)))
            charge = cutoff + 1
            pair = 2 * comb(2 * volume, volume + charge)
            require(change[0] ** 2 + (change[1] // charge) ** 2 == pair**2
                    and change[1] % charge == 0 and change[2] == -charge**2 * change[0],
                    "boundary pair")
    require(jets(1, 0)[0] == jets(1, 1)[0] and jets(1, 0)[1] != jets(1, 1)[1],
            "partition coincidence does not ensure response")
    volume = 800
    for density in (Fraction(1, 2), Fraction(3, 4), Fraction(4, 5)):
        omitted = int(volume * density)
        errors = []
        for cutoff in (omitted - 1, omitted):
            value, first, second = jets(volume, cutoff)
            require(value != 0, "nonzero denominator")
            errors.append((abs(Fraction(value, 2**volume) - 1),
                           abs(Fraction(first, volume * value) + 1),
                           abs(Fraction(second * value - first**2, volume * value**2) + 1)))
        maxima = tuple(map(max, zip(*errors)))
        if density < Fraction(4, 5):
            require(maxima[0] > 10**8 and maxima[1] > Fraction(1, 10), "below threshold")
        else:
            require(max(maxima) < Fraction(1, 10**10), "above threshold")
    cutoff = 100
    weights = [comb(2 * volume, volume + charge) for charge in range(-cutoff, cutoff + 1)]
    susceptibility = Fraction(sum(weight * charge**2 for charge, weight in
                                  enumerate(weights, -cutoff)), volume * sum(weights))
    require(0 < Fraction(1, 2) - susceptibility < Fraction(1, 10000), "zero-angle curvature")
    require(abs(jets(volume, cutoff)[0] - 2**volume) > 2**volume * 10**100,
            "fixed-angle relative error despite accurate curvature")
    require(2 * comb(4, 3) > comb(4, 2), "negative truncated value at pi")


def positive_quadratic(element):
    coefficients = element.to_list()
    if len(coefficients) < 2:
        return bool(coefficients) and coefficients[0] > 0
    radical, constant = coefficients
    if radical > 0:
        return constant >= 0 or 3 * radical**2 > constant**2
    return constant > 0 and constant**2 > 3 * radical**2


def check_critical_edge():
    field = sp.QQ.algebraic_field(sp.sqrt(3))
    one = field.one
    cosine = field.from_sympy(8 * sp.sqrt(3) / 9 - 1)
    sine_squared = one - cosine**2
    slope_squared = sine_squared / (one + cosine)**2
    require((one + cosine)**2 * 27 == one * 64, "exact critical angle")
    for volume in (64, 256, 1024):
        full = (2 * (one + cosine))**volume
        value = one * comb(2 * volume, volume)
        first = second = field.zero
        previous_cosine, current_cosine = one, cosine
        previous_sine, current_sine = field.zero, one
        errors = []
        for charge in range(1, volume + 1):
            if charge in (volume // 2, volume // 2 + 1):
                scaled_slope = first / (value * volume)
                response_squared = sine_squared * (scaled_slope + one / (one + cosine))**2
                curvature = second / (value * volume) - volume * sine_squared * scaled_slope**2
                errors.append((response_squared, (curvature + one / (one + cosine))**2))
            weight = 2 * comb(2 * volume, volume + charge)
            value += weight * current_cosine
            first -= weight * charge * current_sine
            second -= weight * charge**2 * current_cosine
            previous_cosine, current_cosine = current_cosine, 2 * cosine * current_cosine - previous_cosine
            previous_sine, current_sine = current_sine, 2 * cosine * current_sine - previous_sine
        require(value == full and first * (one + cosine) == -volume * full,
                "critical full partition and slope divided by sine")
        require(second == full * (volume**2 * slope_squared - volume * one / (one + cosine)),
                "critical full second derivative")
        for index, scale in enumerate((volume * one, one / (volume * one))):
            scaled = [pair[index] * scale for pair in errors]
            require(all(positive_quadratic(100 * one - error) for error in scaled)
                    and any(positive_quadratic(1000 * error - one) for error in scaled),
                    "critical squared error envelope")


def check_gaussian():
    excess = sp.symbols('excess', nonnegative=True)
    charge = 1 + excess
    for order in range(3):
        slack = sp.Poly(4 * charge**order - (charge + 1)**order, excess)
        require(all(term >= 0 for term in slack.all_coeffs()), 'dyadic ratio majorant')
    require(Fraction(4, 2**3) < 1, 'largest geometric ratio')
    for cutoff in range(1, 24):
        masses = [Fraction(1, 2 ** (charge**2)) for charge in range(cutoff + 1)]
        for charge in range(1, cutoff):
            require(masses[charge + 1] / masses[charge] == Fraction(1, 2 ** (2 * charge + 1)),
                    "Gaussian ratio")
        for order in range(3):
            partial = sum(Fraction(charge**order, 2 ** (charge**2))
                          for charge in range(cutoff, cutoff + 15))
            bound = masses[cutoff] * cutoff**order / (1 - Fraction(4, 2 ** (2 * cutoff + 1)))
            require(partial <= bound, "Gaussian positive tail bound")


class Radical:
    def __init__(self, rational, radical=0):
        self.real, self.root = rational, radical

    def __add__(self, other):
        return Radical(self.real + other.real, self.root + other.root)

    def __mul__(self, other):
        if isinstance(other, int):
            return Radical(self.real * other, self.root * other)
        return Radical(self.real * other.real + 3 * self.root * other.root,
                       self.real * other.root + self.root * other.real)

    def positive(self):
        if self.real >= 0 and self.root >= 0:
            return self.real + self.root > 0
        if self.real <= 0 and self.root <= 0:
            return False
        return (self.real**2 - 3 * self.root**2) * self.real > 0


def check_integer_radicals(volume):
    cosine = Radical(-9, 8)
    sine2 = Radical(81) + cosine * cosine * -1
    divisor = Radical(9) + cosine
    value, first, second = Radical(comb(2 * volume, volume)), Radical(0), Radical(0)
    real, imag = Radical(1), Radical(0)
    for charge in range(1, volume // 2 + 1):
        real, imag = real * cosine + imag * sine2 * -1, imag * cosine + real
        weight = 2 * comb(2 * volume, volume + charge)
        value = value * 9 + real * weight
        first = first * 9 + imag * (-charge * weight)
        second = second * 9 + real * (-charge**2 * weight)
        if charge < volume // 2 - 1:
            continue
        den = value * divisor * volume
        delta = first * divisor + value * volume
        curv = (second * value + first * first * sine2 * -1) * divisor + value * value * (9 * volume)
        tests = [(delta * delta * sine2 * volume, den * den),
                 (curv * curv, den * den * value * value * volume)]
        if charge == volume // 2 - 1:
            passed = [False, False]
        for index, (num, denom) in enumerate(tests):
            require((denom * 100 + num * -1).positive(), 'exact upper')
            passed[index] |= (num * 1000 + denom * -1).positive()
    require(all(passed), 'exact lower')


def masses(model, volume, scale):
    width = scale * volume
    if model == 'binomial':
        result = [mp.mpf(comb(2 * volume, volume)) / 4**volume]
        for charge in range(volume):
            result.append(result[-1] * (volume - charge) / (volume + charge + 1))
        return result
    end = 2 * volume
    if model == 'gaussian_villain':
        norm = mp.sqrt(2 * mp.pi * width)
        return [mp.exp(-charge**2 / (2 * width)) / norm for charge in range(end + 1)]
    result = [mp.zero] * (end + 2)
    result[end] = mp.one
    for charge in range(end, 0, -1):
        result[charge - 1] = result[charge + 1] + 2 * charge * result[charge] / width
    norm = 2 * mp.fsum(result) - result[0]
    return [weight / norm for weight in result]


def diagnose(model, volume):
    scale = mp.mpf('0.4')
    angle = mp.pi / 2
    if model == 'gaussian_villain':
        cost, slope, curvature = scale * angle**2 / 2, -scale * angle, -scale
        def saddle(density):
            return density / scale, scale, density**2 / (2 * scale)
        root = scale * angle
    elif model == 'skellam':
        cost, slope, curvature = scale, -scale, mp.zero
        def saddle(density):
            tilt = mp.asinh(density / scale)
            variance = mp.hypot(scale, density)
            return tilt, variance, density * tilt - variance + scale
        root = mp.findroot(lambda density: saddle(density)[2] - cost, (scale, 2 * scale))
    else:
        angle = mp.acos(8 * mp.sqrt(3) / 9 - 1)
        cost = -2 * mp.log(mp.cos(angle / 2))
        slope, curvature = -mp.tan(angle / 2), -1 / (1 + mp.cos(angle))
        def saddle(density):
            tilt = 2 * mp.atanh(density)
            return tilt, (1 - density**2) / 2, density * tilt + mp.log1p(-density**2)
        root = mp.mpf('0.5')
    full = mp.exp(-volume * cost)
    tilt_star = saddle(root)[0]
    gap = mp.log(volume) / tilt_star
    centers = [volume * root + sign * gap / 2 for sign in (-1, 1)]
    limits = [mp.findroot(lambda edge: volume * (saddle(edge / volume)[2] - cost)
                          - sign * mp.log(volume) / 2, center)
              for sign, center in zip((-1, 1), centers)]
    require(max(abs(edge - center) for edge, center in zip(limits, centers)) < 1, 'centers')
    middle = int(volume * root)
    edges = {1, 2, int(mp.sqrt(volume)), int(mp.ceil(mp.root(volume**3, 4))), middle,
             int(17 * volume // 20), *(int(center) for center in centers)}
    weights = masses(model, volume, scale)
    if model == 'skellam':
        reference = mp.exp(-scale * volume) * mp.besseli(middle, scale * volume)
        require(abs(weights[middle] / reference - 1) < mp.mpf('1e-55'), 'Bessel check')
    if model == 'binomial':
        stop = int(mp.ceil(mp.root(volume**3, 4)))
        for cutoff in (stop, stop + 1):
            norm = 2 * mp.fsum(weights[:cutoff]) - weights[0]
            moment = 2 * mp.fsum(charge**2 * weights[charge] for charge in range(cutoff))
            require(abs(moment / (norm * volume) - mp.mpf('0.5')) < mp.mpf('1e-4'), 'chi')
        require(saddle(mp.mpf(stop) / volume)[2] < mp.log(2), 'pi/2 below threshold')
    phase = mp.expj(angle)
    tails = {}
    sums = [mp.zero] * 3
    needed = edges | {edge + 1 for edge in edges}
    wave = phase ** (len(weights) - 1)
    for charge in range(len(weights) - 1, 0, -1):
        term = weights[charge] * wave
        for order in range(3):
            sums[order] += term
            term *= mp.j * charge / volume
        if charge in needed:
            tails[charge] = tuple(sums)
        wave *= phase.conjugate()
    residuals, ratios = [0, 0], []
    for edge in sorted(edges):
        density = mp.mpf(edge) / volume
        tilt, variance, rate = saddle(density)
        scale_b = mp.exp(volume * (cost - rate)) / mp.sqrt(volume)
        step = phase * mp.exp(-tilt)
        coeff = phase**edge / ((1 - step) * mp.sqrt(2 * mp.pi * variance))
        maxima = [0] * 3
        errors = []
        for offset in (0, 1):
            tail = tails[edge + offset]
            raw = [2 * part.real / full for part in tail]
            jets = [raw[0], raw[1] - slope * raw[0],
                    raw[2] - 2 * slope * raw[1] + (slope**2 - curvature / volume) * raw[0]]
            for order in range(3):
                if not offset:
                    actual = tail[order] * mp.exp(volume * rate) * mp.sqrt(2 * mp.pi * volume * variance)
                    residuals[0] = max(residuals[0], abs(actual / phase**edge - (mp.j * density)**order / (1 - step)))
                prediction = 2 * (coeff * step**offset * (-slope + mp.j * density)**order).real
                residuals[1] = max(residuals[1], abs(jets[order] / scale_b - prediction))
                maxima[order] = max(maxima[order], abs(jets[order] / scale_b))
            if edge in (middle, int(centers[0]), int(centers[1])):
                value = 1 - raw[0]
                response = (slope - raw[1]) / value
                second = (curvature + volume * (slope**2 - raw[2])) / value - volume * response**2
                errors.append((abs(response - slope), abs(second - curvature)))
        ratios.extend(maxima)
        if edge == middle:
            largest = list(map(max, zip(*errors)))
            scaled = [largest[0] * mp.sqrt(volume), largest[1] / mp.sqrt(volume)]
            require(min(scaled) > mp.mpf('0.001') and max(scaled) < 20, 'middle')
        for index, center in enumerate(centers):
            if edge == int(center):
                require(max(pair[index] for pair in errors) > mp.mpf('0.001'), 'rounded center')
    require(max(residuals) < mp.mpf(30) / volume, 'tail residuals')
    require(mp.mpf('0.001') < min(ratios) <= max(ratios) < 10, 'adjacent bounds')
    level_gap = limits[1] - limits[0]
    require(abs(gap - level_gap) < mp.mpf('0.01'), 'continuous level gap')
    metrics = {
        'eq1_max_residual': residuals[0], 'eq2_max_residual': residuals[1],
        'eq3_min_ratio': min(ratios), 'eq3_max_ratio': max(ratios),
        'center_gap': gap, 'continuous_level_gap': level_gap,
        'sqrt_V_times_response_error': scaled[0], 'curvature_error_over_sqrt_V': scaled[1],
    }
    return {'model': model, 'volume': volume, 'crossing_floor': middle, 'edges': sorted(edges),
            **{key: mp.nstr(value, 15) for key, value in metrics.items()}}


def main():
    critical = (64, 256, 1024)
    symbolic_checks()
    check_binomial()
    check_critical_edge()
    for volume in critical:
        check_integer_radicals(volume)
    check_gaussian()
    mp.dps = 70
    certificate = {
        'exact': {'symbolic_identities': True, 'integer_jets_through': 80,
                  'threshold_volume': 800, 'dyadic_ratio_bound': True,
                  'critical_volumes': critical, 'squared_error_interval': ['1/1000', '100']},
        'working_decimal_digits': mp.dps,
        'diagnostics': [diagnose(model, volume)
                        for model in ('gaussian_villain', 'skellam', 'binomial')
                        for volume in (200, 1000, 4000)],
    }
    output = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_bytes((json.dumps(certificate, indent=2, sort_keys=True) + '\n').encode('utf-8'))
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
