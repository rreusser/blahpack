// target: lib/lapack/zgtts2/lib/base.js
// expect: sumsq
function quotient( out, ar, ai, br, bi ) {
	out[ 0 ] = ( ( ar * br ) + ( ai * bi ) ) / ( ( br * br ) + ( bi * bi ) );
	out[ 1 ] = ( ( ai * br ) - ( ar * bi ) ) / ( ( br * br ) + ( bi * bi ) );
	return out;
}

export default quotient;
