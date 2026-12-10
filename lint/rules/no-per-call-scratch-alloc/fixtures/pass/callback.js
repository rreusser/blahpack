// target: lib/lapack/dfoo/lib/base.js
// A module that takes a callback keeps per-call arrays: user code could re-enter it.

/**
* @param {Function} select - eigenvalue selector
* @returns {number} count
*/
function dfoo( select ) {
	const m = new Int32Array( 1 );
	if ( select( m[ 0 ] ) ) {
		m[ 0 ] += 1;
	}
	return m[ 0 ];
}

export default dfoo;
