// target: lib/lapack/dlarnv/lib/base.js
// expect: mathLog
function normal( u ) {
	return Math.sqrt( -2.0 * Math[ 'log' ]( u ) );
}

export default normal;
