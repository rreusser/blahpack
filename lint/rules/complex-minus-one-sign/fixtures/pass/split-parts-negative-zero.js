// target: lib/lapack/ztrti2/lib/base.js
let ajjR;
let ajjI;
let tR;
let tI;

function unitDiagonal() {
	ajjR = -1.0;
	ajjI = -0.0; // AJJ = -ONE with the complex ONE = (1, 0): (-1, -0)
	tR = -1.0;
	tI = 0.5;
	return [ ajjR, ajjI, tR, tI ];
}

export default unitDiagonal;
