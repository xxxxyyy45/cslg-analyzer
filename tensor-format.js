const parameters = ["a", "b", "c", "d"];
const zeroTolerance = 1e-8;
const isZero = (value) => Math.abs(value) < zeroTolerance;

function smallFraction(value) {
  for (let denominator = 1; denominator <= 12; denominator++) {
    const numerator = Math.round(value * denominator);
    if (numerator > 0 && numerator <= 36 &&
        Math.abs(value - numerator / denominator) < zeroTolerance) {
      return { numerator, denominator };
    }
  }
  return null;
}

function formatMagnitude(value, parameter) {
  const rational = smallFraction(value);
  if (rational) {
    const { numerator, denominator } = rational;
    return `${numerator === 1 ? "" : numerator}${parameter}${denominator === 1 ? "" : "/" + denominator}`;
  }
  for (const radicand of [2, 3]) {
    const ratio = smallFraction(value / Math.sqrt(radicand));
    if (ratio) {
      const { numerator, denominator } = ratio;
      return `${numerator === 1 ? "" : numerator}√${radicand}·${parameter}${denominator === 1 ? "" : "/" + denominator}`;
    }
  }
  return `${Number(value.toPrecision(6))}·${parameter}`;
}

function joinTerm(expression, sign, term) {
  if (!expression) return sign < 0 ? `−${term}` : term;
  return `${expression} ${sign < 0 ? "−" : "+"} ${term}`;
}

function formatLinear(coefficients) {
  let expression = "";
  coefficients.forEach((coefficient, index) => {
    if (!isZero(coefficient)) {
      expression = joinTerm(expression, coefficient, formatMagnitude(Math.abs(coefficient), parameters[index]));
    }
  });
  return expression || "0";
}

export function formatTensor(basis) {
  const component = (index) => formatLinear(basis.map((vector) => vector[index]));
  return [[component(0), component(1)], [component(2), component(3)]];
}

function formatAngular(constant, cosine, sine) {
  let expression = constant.some((value) => !isZero(value)) ? formatLinear(constant) : "";
  for (const [coefficients, harmonic] of [[cosine, "cos(2θ)"], [sine, "sin(2θ)"]]) {
    const nonzero = coefficients.filter((value) => !isZero(value));
    if (!nonzero.length) continue;
    const sign = Math.sign(nonzero[0]);
    const coefficient = formatLinear(coefficients.map((value) => value * sign));
    const term = nonzero.length === 1 ? coefficient : `(${coefficient})`;
    expression = joinTerm(expression, sign, `${term} ${harmonic}`);
  }
  return expression || "0";
}

export function formatSseSne(basis) {
  // Longitudinal and transverse projections with e_perp = (-sin θ, cos θ).
  const select = (project) => basis.map(project);
  const offDiagonal = select(([, xy, yx]) => (xy + yx) / 2);
  return {
    sse: formatAngular(
      select(([xx, , , yy]) => (xx + yy) / 2),
      select(([xx, , , yy]) => (xx - yy) / 2),
      offDiagonal,
    ),
    sne: formatAngular(
      select(([, xy, yx]) => (yx - xy) / 2),
      offDiagonal,
      select(([xx, , , yy]) => (yy - xx) / 2),
    ),
  };
}
