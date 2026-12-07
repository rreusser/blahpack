// target: lib/lapack/zladiv/lib/base.js
// LAPACK's ZLADIV is its own algorithm (Baudin–Smith), exempt here.
function zladiv( ar, ai, br, bi, out ) {
	const den = ( br * br ) + ( bi * bi );
	out[ 0 ] = ( ( ar * br ) + ( ai * bi ) ) / den;
	out[ 1 ] = ( ( ai * br ) - ( ar * bi ) ) / den;
	return out;
}

export default zladiv;
