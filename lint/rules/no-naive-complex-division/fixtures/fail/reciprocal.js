// target: lib/lapack/zlahef/lib/base.js
// expect: recip
function inverse( out, br, bi ) {
	const s = 1.0 / ( ( br * br ) + ( bi * bi ) );
	out[ 0 ] = br * s;
	out[ 1 ] = -bi * s;
	return out;
}

export default inverse;
