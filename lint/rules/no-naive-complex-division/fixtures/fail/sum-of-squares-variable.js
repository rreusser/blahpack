// target: lib/lapack/zgttrf/lib/base.js
// expect: sumsq
function quotient( out, ar, ai, br, bi ) {
	let den;
	den = ( br * br ) + ( bi * bi );
	out[ 0 ] = ( ( ar * br ) + ( ai * bi ) ) / den;
	out[ 1 ] = ( ( ai * br ) - ( ar * bi ) ) / den;
	return out;
}

export default quotient;
