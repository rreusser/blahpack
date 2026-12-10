// target: lib/lapack/zlahqr/lib/base.js
// Products of parameters that are not strides, with no offset term.
function cmul( ar, ai, br, bi, out ) {
	out[ 0 ] = ( ar * br ) - ( ai * bi );
	out[ 1 ] = ( ar * bi ) + ( ai * br );
}

export default cmul;
