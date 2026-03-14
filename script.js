function mod(a, m) {
  return ((a % m) + m) % m;
}

function gcd(a, b) {
  a = Math.abs(a);
  b = Math.abs(b);
  while (b !== 0) {
    [a, b] = [b, a % b];
  }
  return a;
}

// Extended Euclidean Algorithm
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
  if (g !== 1) return null;
  return mod(x, m);
}

function matrixToPrettyString(M) {
  return M.map(row => "[ " + row.join(" , ") + " ]").join("\n");
}

function buildMatrixInputs() {
  const n = parseInt(document.getElementById("n").value, 10);
  const matrixDiv = document.getElementById("matrix");
  matrixDiv.innerHTML = "";

  const table = document.createElement("table");

  for (let i = 0; i < n; i++) {
    const tr = document.createElement("tr");
    for (let j = 0; j < n; j++) {
      const td = document.createElement("td");
      const inp = document.createElement("input");
      inp.type = "number";
      inp.value = i === j ? "1" : "0";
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
  const n = parseInt(document.getElementById("n").value, 10);
  const inputs = document.querySelectorAll("#matrix input");
  const A = Array.from({ length: n }, () => Array(n).fill(0));

  inputs.forEach(inp => {
    const r = parseInt(inp.dataset.r, 10);
    const c = parseInt(inp.dataset.c, 10);
    A[r][c] = parseInt(inp.value, 10) || 0;
  });

  return A;
}

function determinant2x2(A) {
  return A[0][0] * A[1][1] - A[0][1] * A[1][0];
}

function adjugate2x2(A, m) {
  return [
    [mod(A[1][1], m), mod(-A[0][1], m)],
    [mod(-A[1][0], m), mod(A[0][0], m)]
  ];
}

function invertMatrixMod(A, m) {
  const n = A.length;

  const aug = Array.from({ length: n }, (_, i) => {
    const row = [];
    for (let j = 0; j < n; j++) row.push(mod(A[i][j], m));
    for (let j = 0; j < n; j++) row.push(i === j ? 1 : 0);
    return row;
  });

  const steps = [];
  steps.push("Starting augmented matrix [A | I]:\n" + matrixToPrettyString(aug));

  for (let col = 0; col < n; col++) {
    let pivotRow = -1;

    for (let r = col; r < n; r++) {
      if (modInv(aug[r][col], m) !== null) {
        pivotRow = r;
        break;
      }
    }

    if (pivotRow === -1) {
      return { inverse: null, steps };
    }

    if (pivotRow !== col) {
      [aug[pivotRow], aug[col]] = [aug[col], aug[pivotRow]];
      steps.push(
        `Swap row ${pivotRow + 1} with row ${col + 1}:\n` +
        matrixToPrettyString(aug)
      );
    }

    const pivot = aug[col][col];
    const pivotInv = modInv(pivot, m);

    for (let j = 0; j < 2 * n; j++) {
      aug[col][j] = mod(aug[col][j] * pivotInv, m);
    }

    steps.push(
      `Make pivot in row ${col + 1} equal to 1 by multiplying row ${col + 1} by ${pivotInv} mod ${m}:\n` +
      matrixToPrettyString(aug)
    );

    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = aug[r][col];
      if (factor === 0) continue;

      for (let j = 0; j < 2 * n; j++) {
        aug[r][j] = mod(aug[r][j] - factor * aug[col][j], m);
      }

      steps.push(
        `Eliminate entry in row ${r + 1}, column ${col + 1} using row ${col + 1}:\n` +
        matrixToPrettyString(aug)
      );
    }
  }

  const invA = Array.from({ length: n }, (_, i) =>
    aug[i].slice(n).map(x => mod(x, m))
  );

  steps.push("Final inverse matrix:\n" + matrixToPrettyString(invA));
  return { inverse: invA, steps };
}

function explain2x2Method(A, m) {
  const a = A[0][0];
  const b = A[0][1];
  const c = A[1][0];
  const d = A[1][1];

  const det = determinant2x2(A);
  const detMod = mod(det, m);
  const detInv = modInv(detMod, m);

  let text = "";
  text += "This is a 2 × 2 matrix, so we can use the determinant-adjugate formula.\n\n";
  text += "Step 1: Compute the determinant.\n";
  text += `det(A) = (${a})(${d}) - (${b})(${c}) = ${det}\n`;
  text += `Reduce modulo ${m}: det(A) ≡ ${detMod} (mod ${m})\n\n`;

  text += "Step 2: Check whether the determinant is invertible modulo m.\n";
  text += `gcd(${detMod}, ${m}) = ${gcd(detMod, m)}\n`;

  if (detInv === null) {
    text += `Since gcd(${detMod}, ${m}) ≠ 1, the determinant has no modular inverse.\n`;
    text += "Therefore, the matrix is NOT invertible modulo m.\n";
    return { success: false, text };
  }

  text += `Since gcd(${detMod}, ${m}) = 1, the determinant is invertible modulo ${m}.\n`;
  text += `The modular inverse of ${detMod} is ${detInv}, because ${detMod} × ${detInv} ≡ 1 (mod ${m}).\n\n`;

  text += "Step 3: Compute the adjugate matrix.\n";
  text += "For a 2 × 2 matrix [[a,b],[c,d]], the adjugate is [[d,-b],[-c,a]].\n";
  text += `adj(A) =\n${matrixToPrettyString([[d, -b], [-c, a]])}\n\n`;

  const adjMod = adjugate2x2(A, m);
  text += `Reduce the adjugate modulo ${m}:\n`;
  text += `${matrixToPrettyString(adjMod)}\n\n`;

  const finalInv = adjMod.map(row => row.map(x => mod(x * detInv, m)));
  text += "Step 4: Multiply the adjugate by the modular inverse of the determinant.\n";
  text += `A⁻¹ ≡ ${detInv} · adj(A) (mod ${m})\n\n`;
  text += "Final answer:\n";
  text += matrixToPrettyString(finalInv);

  return { success: true, text, inverse: finalInv };
}

function showResult(message, isError = false) {
  const output = document.getElementById("output");
  output.innerHTML = "";
  const div = document.createElement("div");
  div.textContent = message;
  if (isError) {
    div.style.color = "#b91c1c";
    div.style.fontWeight = "bold";
  } else {
    div.className = "matrix-result";
  }
  output.appendChild(div);
}

function showSteps(message, isError = false) {
  const steps = document.getElementById("steps");
  steps.textContent = message;
  if (isError) {
    steps.style.color = "#b91c1c";
    steps.style.fontWeight = "bold";
  } else {
    steps.style.color = "";
    steps.style.fontWeight = "";
  }
}

function loadExample() {
  document.getElementById("n").value = 2;
  document.getElementById("m").value = 31;
  buildMatrixInputs();

  const example = [
    [4, 6],
    [6, 18]
  ];

  const inputs = document.querySelectorAll("#matrix input");
  inputs.forEach(inp => {
    const r = parseInt(inp.dataset.r, 10);
    const c = parseInt(inp.dataset.c, 10);
    inp.value = example[r][c];
  });

  showSteps("Example loaded. Click “Compute Inverse” to see the full explanation.");
  showResult("Example matrix is ready.");
}

function computeInverse() {
  const m = parseInt(document.getElementById("m").value, 10);

  if (!Number.isInteger(m) || m < 2) {
    showSteps("The modulus must be an integer greater than or equal to 2.", true);
    showResult("Invalid modulus.", true);
    return;
  }

  const A = readMatrix();
  const n = A.length;

  let intro = "";
  intro += `Matrix A:\n${matrixToPrettyString(A)}\n\n`;
  intro += `Modulus m = ${m}\n\n`;
  intro += `The matrix is ${n} × ${n}, so it is square and can potentially have an inverse.\n\n`;

  if (n === 2) {
    const result = explain2x2Method(A, m);
    showSteps(intro + result.text);

    if (result.success) {
      showResult(matrixToPrettyString(result.inverse));
    } else {
      showResult("This matrix is not invertible modulo " + m + ".", true);
    }
    return;
  }

  intro += "Since this is not a 2 × 2 matrix, the app uses Gauss–Jordan elimination modulo m.\n\n";

  const result = invertMatrixMod(A, m);

  if (result.inverse === null) {
    showSteps(
      intro +
      "The algorithm could not find an invertible pivot in one of the columns.\n" +
      "So the matrix is NOT invertible modulo " + m + ".\n\n" +
      result.steps.join("\n\n"),
      true
    );
    showResult("This matrix is not invertible modulo " + m + ".", true);
    return;
  }

  showSteps(intro + result.steps.join("\n\n"));
  showResult(matrixToPrettyString(result.inverse));
}

// Event listeners
document.getElementById("build").addEventListener("click", buildMatrixInputs);
document.getElementById("invert").addEventListener("click", computeInverse);

const exampleBtn = document.getElementById("example");
if (exampleBtn) {
  exampleBtn.addEventListener("click", loadExample);
}

// Initial build
buildMatrixInputs();