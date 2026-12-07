// target: lib/lapack/dlae2/lib/base.js
// A real formula: half a sum under a square root, but no magnitude-plus-modulus.
function half( a, b ) {
	return Math.sqrt( ( a + b ) * 0.5 ) + Math.sqrt( Math.abs( a ) * 0.5 );
}

export default half;
