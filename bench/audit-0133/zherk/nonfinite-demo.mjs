// zherk no-transpose: reference skips A(j,l) = 0 (IF (A(J,L).NE.DCMPLX(ZERO))), so Inf in A(i,l) does not reach C(i,j).
import Complex128Array from '../../../node_modules/@stdlib/array/complex128/lib/index.js';
import cur from '../../../lib/blas/zherk/lib/base.js';
import proto from './proto.mjs';
import ref from './ref.mjs';
for ( const [ name, f ] of [ [ 'current', cur ], [ 'proto', proto ], [ 'ref', ref ] ] ) {
	const A = new Complex128Array( [ 0, 0, Infinity, 0 ] ); // A = [0; Inf], N = 2, K = 1
	const C = new Complex128Array( [ 1, 0, 2, 3, 9, 9, 4, 0 ] );
	f( 'lower', 'no-transpose', 2, 1, 1.0, A, 1, 2, 0, 1.0, C, 1, 2, 0 );
	console.log( name, 'C(1,0) =', Array.from( new Float64Array( C.buffer ) ).slice( 2, 4 ) );
}
