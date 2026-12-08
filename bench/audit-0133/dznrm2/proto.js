// Prototype (recommended): exact reference order (re then im per element, one
// sequential amed chain), 4 complex elements (8 squares) per group, one combined
// range check per group; any non-medium nonzero component hands over to the
// Blue loop (resumed at that element with amed = s, exact) with the reference's combine step (proto1.js).
import { reinterpret } from '../../../lib/util.js';
import { blue } from './proto1.js';
const QLO = 2.2250738585072014e-308;   // 2^-1022
const QHI = 1.9979190722022350e+146 * 1.9979190722022350e+146; // 2^972
function ok( v, q ) { return ( q >= QLO && q <= QHI ) || v === 0.0; }
function dznrm2( N, x, strideX, offsetX ) {
	let s, a0, a1, a2, a3, a4, a5, a6, a7, q0, q1, q2, q3, q4, q5, q6, q7, ix, i;
	if ( N <= 0 ) return 0.0;
	const xv = reinterpret( x, 0 );
	const st = 2 * strideX;
	s = 0.0;
	ix = 2 * offsetX;
	const m = N - ( N % 4 );
	for ( i = 0; i < m; i += 4 ) {
		a0 = xv[ ix ]; a1 = xv[ ix + 1 ]; a2 = xv[ ix + st ]; a3 = xv[ ix + st + 1 ];
		a4 = xv[ ix + 2 * st ]; a5 = xv[ ix + 2 * st + 1 ]; a6 = xv[ ix + 3 * st ]; a7 = xv[ ix + 3 * st + 1 ];
		q0 = a0 * a0; q1 = a1 * a1; q2 = a2 * a2; q3 = a3 * a3; q4 = a4 * a4; q5 = a5 * a5; q6 = a6 * a6; q7 = a7 * a7;
		if ( !( ok( a0, q0 ) && ok( a1, q1 ) && ok( a2, q2 ) && ok( a3, q3 ) && ok( a4, q4 ) && ok( a5, q5 ) && ok( a6, q6 ) && ok( a7, q7 ) ) ) {
			return blue( N, xv, st, ix, i, s );
		}
		s = s + q0 + q1 + q2 + q3 + q4 + q5 + q6 + q7;
		ix += 4 * st;
	}
	for ( ; i < N; i++ ) {
		a0 = xv[ ix ]; a1 = xv[ ix + 1 ];
		q0 = a0 * a0; q1 = a1 * a1;
		if ( !( ok( a0, q0 ) && ok( a1, q1 ) ) ) return blue( N, xv, st, ix, i, s );
		s = s + q0 + q1;
		ix += st;
	}
	return Math.sqrt( s );
}
export default dznrm2;
