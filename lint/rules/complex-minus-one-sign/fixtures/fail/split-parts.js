// target: lib/lapack/ztrti2/lib/base.js
// expect: splitPositiveZero
let ajjR;
let ajjI;

function unitDiagonal() {
	ajjR = -1.0;
	ajjI = 0.0;
	return [ ajjR, ajjI ];
}

export default unitDiagonal;
