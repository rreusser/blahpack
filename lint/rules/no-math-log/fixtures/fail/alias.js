// target: lib/lapack/dlarrb/lib/base.js
// expect: mathLog
const ln = Math.log;

function maxit( width, tol ) {
	return ( ( ln( width ) - ln( tol ) ) / ln( 2.0 ) ) | 0;
}

export default maxit;
