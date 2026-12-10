// target: lib/arpack/dfoo/lib/base.js
// Arrays stored on a state object outlive the call; problem-sized arrays are another rule's business.
function dfoo( state, N ) {
	state.rnorm = new Float64Array( 1 );
	const work = new Float64Array( N );
	return work;
}

export default dfoo;
