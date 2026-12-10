// target: lib/lapack/dfoo/lib/base.js
// expect: scratch
// A one-element out-parameter allocated on every call.
import dlartg from '../../dlartg/lib/base.js';

function dfoo( f, g ) {
	const cs = new Float64Array( 1 );
	const sn = new Float64Array( 1 );
	const r = new Float64Array( 1 );
	dlartg( f, g, cs, sn, r );
	return cs[ 0 ] + sn[ 0 ] + r[ 0 ];
}

export default dfoo;
