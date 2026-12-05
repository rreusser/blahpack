// target: lib/lapack/zlansy/lib/base.js
// expect: naive
function modulus( re, im ) {
	return Math.sqrt( ( re * re ) + ( im * im ) );
}

export default modulus;
