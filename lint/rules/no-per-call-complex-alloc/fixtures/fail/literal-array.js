// target: lib/lapack/zfoo/lib/base.js
// expect: scratch
// A literal array built inside a loop.
import zlarf1f from '../../zlarf1f/lib/base.js';

function zfoo( N, tauv ) {
	let i;
	for ( i = 0; i < N; i++ ) {
		zlarf1f( N, new Complex128Array( [ tauv[ 2 * i ], -tauv[ ( 2 * i ) + 1 ] ] ), 0 );
	}
}

export default zfoo;
