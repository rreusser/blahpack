// target: lib/lapack/dlartgp/lib/base.js
// expect: count
// The reference calls SIGN twice (CS = SIGN( ONE, F ), SN = SIGN( ONE, G )); the
// ternaries take F = -0 as positive.
function dlartgp( f, g, cs, sn ) {
	if ( g === 0.0 ) {
		cs[ 0 ] = ( f >= 0.0 ) ? 1.0 : -1.0;
		sn[ 0 ] = 0.0;
		return;
	}
	if ( f === 0.0 ) {
		cs[ 0 ] = 0.0;
		sn[ 0 ] = ( g >= 0.0 ) ? 1.0 : -1.0;
	}
}

export default dlartgp;
