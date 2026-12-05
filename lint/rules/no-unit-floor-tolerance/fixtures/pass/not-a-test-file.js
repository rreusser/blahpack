// target: lib/lapack/dgecon/lib/base.js
// Source files are out of scope: only tests compare against expected values.
function scale( x ) {
	return Math.max( Math.abs( x ), 1.0 );
}

export default scale;
