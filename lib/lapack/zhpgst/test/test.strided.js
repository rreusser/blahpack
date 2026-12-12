/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpptrf from '../../zpptrf/lib/base.js';
import zhpgst from './../lib/strided.js';

// FIXTURES //

import itype1_upper_3 from './fixtures/itype1_upper_3.json' with { type: 'json' };
import itype1_lower_3 from './fixtures/itype1_lower_3.json' with { type: 'json' };
import itype2_upper_3 from './fixtures/itype2_upper_3.json' with { type: 'json' };
import itype2_lower_3 from './fixtures/itype2_lower_3.json' with { type: 'json' };
import itype3_upper_3 from './fixtures/itype3_upper_3.json' with { type: 'json' };
import itype3_lower_3 from './fixtures/itype3_lower_3.json' with { type: 'json' };
import itype1_upper_4 from './fixtures/itype1_upper_4.json' with { type: 'json' };
import itype1_lower_4 from './fixtures/itype1_lower_4.json' with { type: 'json' };
import itype2_upper_4 from './fixtures/itype2_upper_4.json' with { type: 'json' };
import itype2_lower_4 from './fixtures/itype2_lower_4.json' with { type: 'json' };
import itype3_upper_4 from './fixtures/itype3_upper_4.json' with { type: 'json' };
import itype3_lower_4 from './fixtures/itype3_lower_4.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_itype1_upper from './fixtures/n_one_itype1_upper.json' with { type: 'json' };
import n_one_itype1_lower from './fixtures/n_one_itype1_lower.json' with { type: 'json' };
import n_one_itype2 from './fixtures/n_one_itype2.json' with { type: 'json' };
import n_one_itype3 from './fixtures/n_one_itype3.json' with { type: 'json' };

// VARIABLES //

// 3x3 Hermitian matrices for tests 1-6:
const B3U = [ 10, 0, 2, 1, 8, 0, 3, -2, 1, 1, 6, 0 ];
const B3L = [ 10, 0, 2, -1, 3, 2, 8, 0, 1, -1, 6, 0 ];
const A3U = [ 12, 0, 3, 2, 9, 0, 1, -1, 2, 3, 7, 0 ];
const A3L = [ 12, 0, 3, -2, 1, 1, 9, 0, 2, -3, 7, 0 ];

// 4x4 Hermitian matrices for tests 7-12:
const B4U = [ 20, 0, 3, 1, 15, 0, 1, -2, 2, 3, 12, 0, 4, 1, 1, -1, 3, 2, 10, 0 ];
const B4L = [ 20, 0, 3, -1, 1, 2, 4, -1, 15, 0, 2, -3, 1, 1, 12, 0, 3, -2, 10, 0 ]; // eslint-disable-line max-len
const A4U = [ 18, 0, 5, 2, 14, 0, 2, -1, 4, 3, 11, 0, 3, 1, 1, -2, 2, 1, 8, 0 ];
const A4L = [ 18, 0, 5, -2, 2, 1, 3, -1, 14, 0, 4, -3, 1, 2, 11, 0, 2, -1, 8, 0 ];

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise identical.
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Creates a Complex128Array from interleaved re/im values.
*
* @private
* @param {Array<number>} arr - interleaved values
* @returns {Complex128Array} complex array
*/
function c128( arr ) {
	return new Complex128Array( new Float64Array( arr ) );
}

// TESTS //

test( 'zhpgst is a function', function t() {
	assert.equal( typeof zhpgst, 'function' );
});

test( 'zhpgst: itype1_upper_3', function t() {

	const tc = itype1_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	const info = zhpgst( 1, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype1_lower_3', function t() {

	const tc = itype1_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 1, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype2_upper_3', function t() {

	const tc = itype2_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	const info = zhpgst( 2, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype2_lower_3', function t() {

	const tc = itype2_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 2, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype3_upper_3', function t() {

	const tc = itype3_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	const info = zhpgst( 3, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype3_lower_3', function t() {

	const tc = itype3_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 3, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype1_upper_3: AP(JJ) = ( AP(JJ)-ZDOTC )/BJJ is a complex value over the real BJJ, so the diagonal keeps the reference\'s rounding-level imaginary part', function t() {

	const tc = itype1_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	zhpgst( 1, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	const v = reinterpret( ap, 0 );
	assert.notEqual( tc.AP[ 5 ], 0.0, 'the reference\'s Im( A(2,2) ) is not zero' );
	assert.equal( v[ 5 ], tc.AP[ 5 ], 'Im( A(2,2) )' );
});

test( 'zhpgst: itype1_upper_4', function t() {

	const tc = itype1_upper_4;
	const bp = c128( B4U );
	zpptrf( 'upper', 4, bp, 1, 0 );
	const ap = c128( A4U );
	const info = zhpgst( 1, 'upper', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype1_lower_4', function t() {

	const tc = itype1_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 1, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype2_upper_4', function t() {

	const tc = itype2_upper_4;
	const bp = c128( B4U );
	zpptrf( 'upper', 4, bp, 1, 0 );
	const ap = c128( A4U );
	const info = zhpgst( 2, 'upper', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype2_lower_4', function t() {

	const tc = itype2_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 2, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype3_upper_4', function t() {

	const tc = itype3_upper_4;
	const bp = c128( B4U );
	zpptrf( 'upper', 4, bp, 1, 0 );
	const ap = c128( A4U );
	const info = zhpgst( 3, 'upper', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: itype3_lower_4', function t() {

	const tc = itype3_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 3, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: n_zero (quick return)', function t() {

	const tc = n_zero;
	const ap = c128( [ 0, 0 ] );
	const bp = c128( [ 0, 0 ] );
	const info = zhpgst( 1, 'upper', 0, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zhpgst: n_one_itype1_upper', function t() {

	const tc = n_one_itype1_upper;
	const bp = c128( [ 9, 0 ] );
	zpptrf( 'upper', 1, bp, 1, 0 );
	const ap = c128( [ 12, 0 ] );
	const info = zhpgst( 1, 'upper', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: n_one_itype1_lower', function t() {

	const tc = n_one_itype1_lower;
	const bp = c128( [ 16, 0 ] );
	zpptrf( 'lower', 1, bp, 1, 0 );
	const ap = c128( [ 25, 0 ] );
	const info = zhpgst( 1, 'lower', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: n_one_itype2', function t() {

	const tc = n_one_itype2;
	const bp = c128( [ 4, 0 ] );
	zpptrf( 'upper', 1, bp, 1, 0 );
	const ap = c128( [ 5, 0 ] );
	const info = zhpgst( 2, 'upper', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: n_one_itype3', function t() {

	const tc = n_one_itype3;
	const bp = c128( [ 4, 0 ] );
	zpptrf( 'lower', 1, bp, 1, 0 );
	const ap = c128( [ 5, 0 ] );
	const info = zhpgst( 3, 'lower', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( reinterpret( ap, 0 ), tc.AP, 'AP' );
});

test( 'zhpgst: with strideAP = strideBP = 2 and nonzero offsets, the result equals the unit-stride result bit for bit (unused slots hold NaN)', function t() {
	const cases = [
		[ 1, 'upper', 3, A3U, B3U, itype1_upper_3 ],
		[ 1, 'lower', 3, A3L, B3L, itype1_lower_3 ],
		[ 2, 'upper', 3, A3U, B3U, itype2_upper_3 ],
		[ 2, 'lower', 3, A3L, B3L, itype2_lower_3 ],
		[ 3, 'upper', 3, A3U, B3U, itype3_upper_3 ],
		[ 3, 'lower', 3, A3L, B3L, itype3_lower_3 ],
		[ 1, 'upper', 4, A4U, B4U, itype1_upper_4 ],
		[ 1, 'lower', 4, A4L, B4L, itype1_lower_4 ],
		[ 2, 'upper', 4, A4U, B4U, itype2_upper_4 ],
		[ 2, 'lower', 4, A4L, B4L, itype2_lower_4 ],
		[ 3, 'upper', 4, A4U, B4U, itype3_upper_4 ],
		[ 3, 'lower', 4, A4L, B4L, itype3_lower_4 ]
	];
	let apv;
	let bpv;
	let tc;
	let ap;
	let bp;
	let np;
	let i;
	let k;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ];
		np = tc[ 3 ].length / 2;

		// Unit stride:
		bp = c128( tc[ 4 ] );
		zpptrf( tc[ 1 ], tc[ 2 ], bp, 1, 0 );
		const bpUnit = Array.from( reinterpret( bp, 0 ) );
		ap = c128( tc[ 3 ] );
		assert.equal( zhpgst( tc[ 0 ], tc[ 1 ], tc[ 2 ], ap, 1, 0, bp, 1, 0 ), tc[ 5 ].info );
		const apUnit = Array.from( reinterpret( ap, 0 ) );
		assert.deepStrictEqual( apUnit, tc[ 5 ].AP, 'unit stride, case ' + i );

		// Stride 2, offset 3 (AP) and 5 (BP), NaN everywhere else:
		const as = new Complex128Array( 3 + ( 2 * np ) );
		const bs = new Complex128Array( 5 + ( 2 * np ) );
		apv = reinterpret( as, 0 );
		bpv = reinterpret( bs, 0 );
		apv.fill( NaN );
		bpv.fill( NaN );
		for ( k = 0; k < np; k++ ) {
			apv[ 2 * ( 3 + ( 2 * k ) ) ] = tc[ 3 ][ 2 * k ];
			apv[ ( 2 * ( 3 + ( 2 * k ) ) ) + 1 ] = tc[ 3 ][ ( 2 * k ) + 1 ];
			bpv[ 2 * ( 5 + ( 2 * k ) ) ] = bpUnit[ 2 * k ];
			bpv[ ( 2 * ( 5 + ( 2 * k ) ) ) + 1 ] = bpUnit[ ( 2 * k ) + 1 ];
		}
		const bsBefore = Array.from( bpv );
		assert.equal( zhpgst( tc[ 0 ], tc[ 1 ], tc[ 2 ], as, 2, 3, bs, 2, 5 ), tc[ 5 ].info );
		const apStrided = [];
		for ( k = 0; k < np; k++ ) {
			apStrided.push( apv[ 2 * ( 3 + ( 2 * k ) ) ], apv[ ( 2 * ( 3 + ( 2 * k ) ) ) + 1 ] );
		}
		assert.deepStrictEqual( apStrided, apUnit, 'stride 2, case ' + i );

		// Unused slots stay NaN, and BP is untouched:
		for ( k = 0; k < apv.length; k++ ) {
			if ( k < 6 || ( ( ( k >> 1 ) - 3 ) % 2 ) !== 0 ) {
				assert.ok( Number.isNaN( apv[ k ] ), 'AP slot ' + k + ' written, case ' + i );
			}
		}
		assert.deepStrictEqual( Array.from( bpv ), bsBefore, 'BP changed, case ' + i );
	}
});
