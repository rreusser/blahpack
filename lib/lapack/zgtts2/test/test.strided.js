// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgttrf from './../../zgttrf/lib/base.js';
import zgtts2 from './../lib/strided.js';

// FIXTURES //

import notrans_single_rhs from './fixtures/notrans_single_rhs.json' with { type: 'json' };
import trans_single_rhs from './fixtures/trans_single_rhs.json' with { type: 'json' };
import conjtrans_single_rhs from './fixtures/conjtrans_single_rhs.json' with { type: 'json' };
import notrans_multi_rhs from './fixtures/notrans_multi_rhs.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import n_two_notrans from './fixtures/n_two_notrans.json' with { type: 'json' };
import pivot_notrans from './fixtures/pivot_notrans.json' with { type: 'json' };
import pivot_conjtrans from './fixtures/pivot_conjtrans.json' with { type: 'json' };
import tiny_itrans0 from './fixtures/tiny_itrans0.json' with { type: 'json' };
import tiny_itrans1 from './fixtures/tiny_itrans1.json' with { type: 'json' };
import tiny_itrans2 from './fixtures/tiny_itrans2.json' with { type: 'json' };
import huge_itrans0 from './fixtures/huge_itrans0.json' with { type: 'json' };
import huge_itrans1 from './fixtures/huge_itrans1.json' with { type: 'json' };
import huge_itrans2 from './fixtures/huge_itrans2.json' with { type: 'json' };

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Factorizes and solves: sets up complex tridiag arrays, calls zgttrf, then zgtts2.
* Returns the packed solution B as Float64Array (interleaved re/im).
*/
function solveTridiag( itrans, n, nrhs, dlArr, dArr, duArr, bArr ) {
	const dl = new Complex128Array( dlArr.length / 2 );
	const d = new Complex128Array( dArr.length / 2 );
	const du = new Complex128Array( duArr.length / 2 );
	const du2 = new Complex128Array( Math.max( n - 2, 0 ) );
	const B = new Complex128Array( n * nrhs );
	const ipiv = new Int32Array( n );
	const dlv = reinterpret( dl, 0 );
	const dv = reinterpret( d, 0 );
	const duv = reinterpret( du, 0 );
	const bv = reinterpret( B, 0 );
	let i;

	for ( i = 0; i < dlArr.length; i++ ) {
		dlv[ i ] = dlArr[ i ];
	}
	for ( i = 0; i < dArr.length; i++ ) {
		dv[ i ] = dArr[ i ];
	}
	for ( i = 0; i < duArr.length; i++ ) {
		duv[ i ] = duArr[ i ];
	}
	for ( i = 0; i < bArr.length; i++ ) {
		bv[ i ] = bArr[ i ];
	}

	const info = zgttrf( n, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'zgttrf info' );

	// B strides in complex elements: strideB1 = 1, strideB2 = n
	zgtts2( itrans, n, nrhs, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0, B, 1, n, 0 );

	return bv;
}

// TESTS //

test( 'zgtts2: no-transpose, single RHS (5x5)', function t() {
	const tc = notrans_single_rhs;
	const result = solveTridiag( 0, 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: transpose (itrans=1), single RHS (5x5)', function t() {
	const tc = trans_single_rhs;
	const result = solveTridiag( 1, 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: conjugate transpose (itrans=2), single RHS (5x5)', function t() {
	const tc = conjtrans_single_rhs;
	const result = solveTridiag( 2, 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: no-transpose, multiple RHS (5x5, 2 columns)', function t() {
	const tc = notrans_multi_rhs;
	const result = solveTridiag( 0, 5, 2,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: N=1', function t() {
	const tc = n_one;
	const result = solveTridiag( 0, 1, 1,
		[],
		[ 5, 2 ],
		[],
		[ 10, 4 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: N=2, no-transpose', function t() {
	const tc = n_two_notrans;
	const result = solveTridiag( 0, 2, 1,
		[ 3, 1 ],
		[ 4, 1, 7, 2 ],
		[ 1, 0.5 ],
		[ 5, 1, 10, 3 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: pivoting forced, no-transpose (5x5)', function t() {
	const tc = pivot_notrans;
	const result = solveTridiag( 0, 5, 1,
		[ 10, 1, 10, 1, 10, 1, 10, 1 ],
		[ 1, 0, 1, 0, 1, 0, 1, 0, 1, 0 ],
		[ 2, 0.5, 2, 0.5, 2, 0.5, 2, 0.5 ],
		[ 3, 1, 13, 2, 13, 2, 13, 2, 11, 1 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: pivoting forced, conjugate transpose (5x5)', function t() {
	const tc = pivot_conjtrans;
	const result = solveTridiag( 2, 5, 1,
		[ 10, 1, 10, 1, 10, 1, 10, 1 ],
		[ 1, 0, 1, 0, 1, 0, 1, 0, 1, 0 ],
		[ 2, 0.5, 2, 0.5, 2, 0.5, 2, 0.5 ],
		[ 3, 1, 13, 2, 13, 2, 13, 2, 11, 1 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgtts2: N=0, quick return', function t() {
	const dl = new Complex128Array( 0 );
	const d = new Complex128Array( 0 );
	const du = new Complex128Array( 0 );
	const du2 = new Complex128Array( 0 );
	const B = new Complex128Array( 0 );
	const ipiv = new Int32Array( 0 );
	// Should not throw
	zgtts2( 0, 0, 1, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0, B, 1, 0, 0 );
});

/**
* Scales every entry of an array by a real factor.
*
* @private
* @param {Array<number>} arr - array
* @param {number} sc - scale factor
* @returns {Array<number>} scaled array
*/
function scale( arr, sc ) {
	return arr.map( function s( v ) {
		return sc * v;
	});
}

test( 'zgtts2: entries near 1e-160 and 1e160 (|D|^2 under/overflows) match the reference bit for bit, every itrans', function t() {
	const cases = [
		[ 1.0e-160, [ tiny_itrans0, tiny_itrans1, tiny_itrans2 ] ],
		[ 1.0e160, [ huge_itrans0, huge_itrans1, huge_itrans2 ] ]
	];
	let result;
	let sc;
	let tc;
	let c;
	let k;
	for ( c = 0; c < cases.length; c++ ) {
		sc = cases[ c ][ 0 ];
		for ( k = 0; k < 3; k++ ) {
			tc = cases[ c ][ 1 ][ k ];
			result = solveTridiag( k, 5, 2,
				scale( [ 10, 1, 0.5, 0.25, 10, -3, 1, 2 ], sc ),
				scale( [ 1, 0, 4, -1, 0.5, 0.5, 3, 1, 2, -2 ], sc ),
				scale( [ 2, 0.5, 1, -1, 2, 0.5, 0.5, 1.5 ], sc ),
				scale( [ 3, 1, 13, 2, 1, -2, 5, 2, 11, 1, -1, 4, 2, 0, 0, 3, -7, 1, 1, 1 ], sc ) // eslint-disable-line max-len
			);
			assert.deepStrictEqual( Array.from( result ), tc.B, tc.name );
		}
	}
});
