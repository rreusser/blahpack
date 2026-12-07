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
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let absErr, relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		absErr = Math.abs( actual[ i ] - expected[ i ] );

		// Use absolute tolerance for near-zero values (e.g. imaginary parts of Hermitian diagonal): // eslint-disable-line max-len
		if ( absErr < 1e-13 ) {
			continue;
		}
		relErr = absErr / Math.max( Math.abs( expected[ i ] ), 1e-14 );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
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
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype1_lower_3', function t() {

	const tc = itype1_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 1, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype2_upper_3', function t() {

	const tc = itype2_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	const info = zhpgst( 2, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype2_lower_3', function t() {

	const tc = itype2_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 2, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype3_upper_3', function t() {

	const tc = itype3_upper_3;
	const bp = c128( B3U );
	zpptrf( 'upper', 3, bp, 1, 0 );
	const ap = c128( A3U );
	const info = zhpgst( 3, 'upper', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype3_lower_3', function t() {

	const tc = itype3_lower_3;
	const bp = c128( B3L );
	zpptrf( 'lower', 3, bp, 1, 0 );
	const ap = c128( A3L );
	const info = zhpgst( 3, 'lower', 3, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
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
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype1_lower_4', function t() {

	const tc = itype1_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 1, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype2_upper_4', function t() {

	const tc = itype2_upper_4;
	const bp = c128( B4U );
	zpptrf( 'upper', 4, bp, 1, 0 );
	const ap = c128( A4U );
	const info = zhpgst( 2, 'upper', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype2_lower_4', function t() {

	const tc = itype2_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 2, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype3_upper_4', function t() {

	const tc = itype3_upper_4;
	const bp = c128( B4U );
	zpptrf( 'upper', 4, bp, 1, 0 );
	const ap = c128( A4U );
	const info = zhpgst( 3, 'upper', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
});

test( 'zhpgst: itype3_lower_4', function t() {

	const tc = itype3_lower_4;
	const bp = c128( B4L );
	zpptrf( 'lower', 4, bp, 1, 0 );
	const ap = c128( A4L );
	const info = zhpgst( 3, 'lower', 4, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-13, 'AP' );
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
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpgst: n_one_itype1_lower', function t() {

	const tc = n_one_itype1_lower;
	const bp = c128( [ 16, 0 ] );
	zpptrf( 'lower', 1, bp, 1, 0 );
	const ap = c128( [ 25, 0 ] );
	const info = zhpgst( 1, 'lower', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpgst: n_one_itype2', function t() {

	const tc = n_one_itype2;
	const bp = c128( [ 4, 0 ] );
	zpptrf( 'upper', 1, bp, 1, 0 );
	const ap = c128( [ 5, 0 ] );
	const info = zhpgst( 2, 'upper', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-14, 'AP' );
});

test( 'zhpgst: n_one_itype3', function t() {

	const tc = n_one_itype3;
	const bp = c128( [ 4, 0 ] );
	zpptrf( 'lower', 1, bp, 1, 0 );
	const ap = c128( [ 5, 0 ] );
	const info = zhpgst( 3, 'lower', 1, ap, 1, 0, bp, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( reinterpret( ap, 0 ), tc.AP, 1e-14, 'AP' );
});
