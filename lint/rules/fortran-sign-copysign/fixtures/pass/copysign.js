// target: lib/lapack/dlartgp/lib/base.js
import { copysign } from '../../../util.js';

function dlartgp( f, g, cs, sn ) {
	if ( g === 0.0 ) {
		cs[ 0 ] = copysign( 1.0, f );
		sn[ 0 ] = 0.0;
		return;
	}
	if ( f === 0.0 ) {
		cs[ 0 ] = 0.0;
		sn[ 0 ] = copysign( 1.0, g );
	}
}

export default dlartgp;
