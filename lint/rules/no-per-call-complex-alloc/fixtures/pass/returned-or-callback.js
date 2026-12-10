// target: lib/blas/zfoo/lib/base.js
// A returned result and a caller's callback both keep the object: those stay fresh.
function zfoo( N, w, select ) {
	if ( select( new Complex128( w[ 0 ], w[ 1 ] ) ) ) {
		return N;
	}
	return new Complex128( w[ 0 ], w[ 1 ] );
}

export default zfoo;
