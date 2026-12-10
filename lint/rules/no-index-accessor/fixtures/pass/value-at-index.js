// target: lib/lapack/zlahqr/lib/base.js
// A value helper at an index the caller computed: no stride arithmetic.
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}

export default cabs1;
