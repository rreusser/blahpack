// target: lib/lapack/zlaic1/lib/base.js
// A quadratic-formula root, a four-term sum and two different arrays' elements
// are not the modulus of one complex value.
function other( b, c, sR, sI, cR, cI, x, y, k ) {
	const t = Math.sqrt( ( b * b ) + c );
	const u = Math.sqrt( ( sR * sR ) + ( sI * sI ) + ( cR * cR ) + ( cI * cI ) );
	const w = Math.sqrt( ( x[ k ] * x[ k ] ) + ( y[ k + 1 ] * y[ k + 1 ] ) );
	const z = Math.sqrt( ( x[ k ] * x[ k ] ) + ( x[ k + 2 ] * x[ k + 2 ] ) );
	return t + u + w + z;
}

export default other;
