function mod(a, m) {
  return ((a % m) + m) % m;
}

// Extended Euclid: returns [g, x, y] where ax + by = g = gcd(a,b)
function egcd(a, b) {
  let x0 = 1, y0 = 0;
  let x1 = 0, y1 = 1;
  while (b !== 0) {
    const q = Math.trunc(a / b);
    [a, b] = [b, a - q * b];
    [x0, x1] = [x1, x0 - q * x1];
    [y0, y1] = [y1, y0 - q * y1];
  }
  return [a, x0, y0];
}

function modInv(a, m) {
  a = mod(a, m);
  const [g, x] = egcd(a, m);
  if (g !== 1) return null; // no inverse if gcd(a,m) != 1
  return mod(x, m);
}

// Gauss-Jordan to invert A mod m
function invertMatrixMod(A, m) {
  const n = A.length;

  // Build augmented [A | I]
  const aug = Array.from({ length: n }, (_, i) => {
    const row = Array.from({ length: 2 * n }, (_, j) => {
      if (j < n) return mod(A[i][j], m);
      return (j - n === i) ? 1 : 0;
    });
    return row;
  });

  // For each column, find pivot and eliminate
  for (let col = 0; col < n; col++) {
    // Find a pivot row with invertible element in this column
    let pivotRow = -1;
    for (let r = col; r < n; r++) {
      const inv = modInv(aug[r][col], m);
      if (inv !== null) { pivotRow = r; break; }
    }
    if (pivotRow === -1) {
      return null; // not invertible mod m
    }

    // Swap pivot row into place
    if (pivotRow !== col) {
      [aug[pivotRow], aug[col]] = [aug[col], aug[pivotRow]];
    }

    // Normalize pivot row
    const pivot = aug[col][col];
    const pivotInv = modInv(pivot, m);
    // pivotInv must exist by construction
    for (let j = 0; j < 2 * n; j++) {
      aug[col][j] = mod(aug[col][j] * pivotInv, m);
    }

    // Eliminate column in all other rows
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = aug[r][col];
      if (factor === 0) continue;
      for (let j = 0; j < 2 * n; j++) {
        aug[r][j] = mod(aug[r][j] - factor * aug[col][j], m);
      }
    }
  }

  // Extract right half as inverse
  const invA = Array.from({ length: n }, (_, i) =>
    aug[i].slice(n).map(x => mod(x, m))
  );
  return invA;
}

// ---------- UI ----------
const matrixDiv = document.getElementById("matrix");
const out = document.getElementById("output");
const nInput = document.getElementById("n");
const mInput = document.getElementById("m");

function buildMatrixInputs() {
  const n = parseInt(nInput.value, 10);
  matrixDiv.innerHTML = "";

  const table = document.createElement("table");
  for (let i = 0; i < n; i++) {
    const tr = document.createElement("tr");
    for (let j = 0; j < n; j++) {
      const td = document.createElement("td");
      const inp = document.createElement("input");
      inp.type = "number";
      inp.value = (i === j ? 1 : 0);
      inp.dataset.r = i;
      inp.dataset.c = j;
      td.appendChild(inp);
      tr.appendChild(td);
    }
    table.appendChild(tr);
  }
  matrixDiv.appendChild(table);
}

function readMatrix() {
  const n = parseInt(nInput.value, 10);
  const inputs = matrixDiv.querySelectorAll("input");
  const A = Array.from({ length: n }, () => Array(n).fill(0));
  inputs.forEach(inp => {
    const r = parseInt(inp.dataset.r, 10);
    const c = parseInt(inp.dataset.c, 10);
    A[r][c] = parseInt(inp.value, 10) || 0;
  });
  return A;
}

function formatMatrix(M) {
  return M.map(row => row.map(x => String(x).padStart(4, " ")).join(" ")).join("\n");
}

document.getElementById("build").addEventListener("click", buildMatrixInputs);

document.getElementById("invert").addEventListener("click", () => {
  const m = parseInt(mInput.value, 10);
  if (!Number.isInteger(m) || m < 2) {
    out.textContent = "Modulus m must be an integer ≥ 2.";
    return;
  }

  const A = readMatrix();
  const invA = invertMatrixMod(A, m);

  if (invA === null) {
    out.textContent =
      `Matrix is NOT invertible modulo ${m}.\n` +
      `Reason: no full set of invertible pivots (equivalently det(A) not coprime with ${m}).`;
  } else {
    out.textContent =
      `A^{-1} (mod ${m}) =\n` + formatMatrix(invA);
  }
});

// initial
buildMatrixInputs();