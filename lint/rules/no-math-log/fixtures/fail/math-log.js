// target: lib/lapack/dlarrv/lib/base.js
// expect: mathLog
function tolerance( n, eps ) {
	return 4.0 * Math.log( n ) * eps;
}

export default tolerance;
