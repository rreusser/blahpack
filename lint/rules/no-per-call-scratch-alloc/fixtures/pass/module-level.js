// target: lib/lapack/dfoo/lib/base.js
// Module-level scratch, written before it is read.
import dlartg from '../../dlartg/lib/base.js';

const CS = new Float64Array( 1 );
const SN = new Float64Array( 1 );
const R = new Float64Array( 1 );

function dfoo( f, g ) {
	dlartg( f, g, CS, SN, R );
	return CS[ 0 ] + SN[ 0 ] + R[ 0 ];
}

export default dfoo;
