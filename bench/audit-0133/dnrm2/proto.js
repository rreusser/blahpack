// Prototype (recommended): exact reference order, unrolled by 8, sequential chain, one combined range check per group.
import { blue } from './proto1.js';
const QLO = 2.2250738585072014e-308;
const QHI = 1.9979190722022350e+146 * 1.9979190722022350e+146;
function ok( v, q ) { return ( q >= QLO && q <= QHI ) || v === 0.0; }
function dnrm2( N, x, stride, offset ) {
	let s, v0, v1, v2, v3, v4, v5, v6, v7, q0, q1, q2, q3, q4, q5, q6, q7, ix, i;
	if ( N <= 0 ) return 0.0;
	s = 0.0;
	ix = offset;
	const m = N - ( N % 8 );
	for ( i = 0; i < m; i += 8 ) {
		v0 = x[ ix ]; v1 = x[ ix + stride ]; v2 = x[ ix + 2 * stride ]; v3 = x[ ix + 3 * stride ];
		v4 = x[ ix + 4 * stride ]; v5 = x[ ix + 5 * stride ]; v6 = x[ ix + 6 * stride ]; v7 = x[ ix + 7 * stride ];
		q0 = v0 * v0; q1 = v1 * v1; q2 = v2 * v2; q3 = v3 * v3; q4 = v4 * v4; q5 = v5 * v5; q6 = v6 * v6; q7 = v7 * v7;
		if ( !( ok( v0, q0 ) && ok( v1, q1 ) && ok( v2, q2 ) && ok( v3, q3 ) && ok( v4, q4 ) && ok( v5, q5 ) && ok( v6, q6 ) && ok( v7, q7 ) ) ) {
			return blue( N, x, stride, offset, i, s ); // resume the reference loop here, amed = s
		}
		s = s + q0 + q1 + q2 + q3 + q4 + q5 + q6 + q7;
		ix += 8 * stride;
	}
	for ( ; i < N; i++ ) {
		v0 = x[ ix ];
		q0 = v0 * v0;
		if ( !ok( v0, q0 ) ) return blue( N, x, stride, offset, i, s );
		s += q0;
		ix += stride;
	}
	return Math.sqrt( s );
}
export default dnrm2;
