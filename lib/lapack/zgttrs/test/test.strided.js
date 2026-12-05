import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgttrf from './../../zgttrf/lib/base.js';
import zgttrs from './../lib/strided.js';

// FIXTURES //

import notrans_single_rhs from './fixtures/notrans_single_rhs.json' with { type: 'json' };
import trans_single_rhs from './fixtures/trans_single_rhs.json' with { type: 'json' };
import conjtrans_single_rhs from './fixtures/conjtrans_single_rhs.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import pivot_multi_rhs from './fixtures/pivot_multi_rhs.json' with { type: 'json' };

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

function solveTridiag( trans, n, nrhs, dlArr, dArr, duArr, bArr ) {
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
	let info, i;

	for ( i = 0; i < dlArr.length; i++ ) { dlv[ i ] = dlArr[ i ]; }
	for ( i = 0; i < dArr.length; i++ ) { dv[ i ] = dArr[ i ]; }
	for ( i = 0; i < duArr.length; i++ ) { duv[ i ] = duArr[ i ]; }
	for ( i = 0; i < bArr.length; i++ ) { bv[ i ] = bArr[ i ]; }

	info = zgttrf( n, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'zgttrf info' );

	info = zgttrs( trans, n, nrhs, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0, B, 1, n, 0 );
	assert.equal( info, 0, 'zgttrs info' );

	return bv;
}

test( 'zgttrs: no-transpose, single RHS (5x5)', function t() {
	const tc = notrans_single_rhs;
	const result = solveTridiag( 'no-transpose', 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgttrs: transpose, single RHS (5x5)', function t() {
	const tc = trans_single_rhs;
	const result = solveTridiag( 'transpose', 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgttrs: conjugate transpose, single RHS (5x5)', function t() {
	const tc = conjtrans_single_rhs;
	const result = solveTridiag( 'conjugate-transpose', 5, 1,
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 2, 1, 2, 1, 2, 1, 2, 1, 2, 1 ],
		[ -1, 0, -1, 0, -1, 0, -1, 0 ],
		[ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgttrs: N=1', function t() {
	const tc = n_one;
	const result = solveTridiag( 'no-transpose', 1, 1, [], [ 5, 2 ], [], [ 10, 4 ] );
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});

test( 'zgttrs: N=0, quick return', function t() {
	const dl = new Complex128Array( 0 );
	const d = new Complex128Array( 0 );
	const du = new Complex128Array( 0 );
	const du2 = new Complex128Array( 0 );
	const B = new Complex128Array( 0 );
	const ipiv = new Int32Array( 0 );
	const info = zgttrs( 'no-transpose', 0, 1, dl, 1, 0, d, 1, 0, du, 1, 0, du2, 1, 0, ipiv, 1, 0, B, 1, 0, 0 );
	assert.equal( info, 0 );
});

test( 'zgttrs: pivoting forced, multiple RHS (5x5)', function t() {
	const tc = pivot_multi_rhs;
	const result = solveTridiag( 'no-transpose', 5, 2,
		[ 10, 1, 10, 1, 10, 1, 10, 1 ],
		[ 1, 0, 1, 0, 1, 0, 1, 0, 1, 0 ],
		[ 2, 0.5, 2, 0.5, 2, 0.5, 2, 0.5 ],
		[ 3, 1, 13, 2, 13, 2, 13, 2, 11, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0 ]
	);
	assertArrayClose( result, tc.B, 1e-14, 'B' );
});
