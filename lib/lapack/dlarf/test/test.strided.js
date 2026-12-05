/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarf from './../lib/strided.js';

// FIXTURES //

import left_3x3 from './fixtures/left_3x3.json' with { type: 'json' };
import right_3x3 from './fixtures/right_3x3.json' with { type: 'json' };
import tau_zero from './fixtures/tau_zero.json' with { type: 'json' };
import left_2x3 from './fixtures/left_2x3.json' with { type: 'json' };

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
	let relErr, i;
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		if ( !( relErr <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
		}
	}
}

// C is 3x3 or 2x3 col-major, LDA=4 in Fortran -> we use LDA=3 or LDA=2 for exact packing // eslint-disable-line max-len

test( 'dlarf: left 3x3', function t() {

	const tc = left_3x3;
	const C = new Float64Array( 9 );
	C[ 0 ] = 1;
	C[ 1 ] = 4;
	C[ 2 ] = 7;
	C[ 3 ] = 2;
	C[ 4 ] = 5;
	C[ 5 ] = 8;
	C[ 6 ] = 3;
	C[ 7 ] = 6;
	C[ 8 ] = 9;
	const v = new Float64Array( [ 1.0, 0.5, 0.25 ] );
	const WORK = new Float64Array( 3 );
	dlarf( 'left', 3, 3, v, 1, 0, 1.5, C, 1, 3, 0, WORK, 1, 0 );
	assertArrayClose( C, tc.C, 1e-14, 'C' );
});

test( 'dlarf: right 3x3', function t() {

	const tc = right_3x3;
	const C = new Float64Array( 9 );
	C[ 0 ] = 1;
	C[ 1 ] = 4;
	C[ 2 ] = 7;
	C[ 3 ] = 2;
	C[ 4 ] = 5;
	C[ 5 ] = 8;
	C[ 6 ] = 3;
	C[ 7 ] = 6;
	C[ 8 ] = 9;
	const v = new Float64Array( [ 1.0, 0.5, 0.25 ] );
	const WORK = new Float64Array( 3 );
	dlarf( 'right', 3, 3, v, 1, 0, 1.5, C, 1, 3, 0, WORK, 1, 0 );
	assertArrayClose( C, tc.C, 1e-14, 'C' );
});

test( 'dlarf: tau=0 (identity)', function t() {

	const tc = tau_zero;
	const C = new Float64Array( 4 );
	C[ 0 ] = 1;
	C[ 1 ] = 3;
	C[ 2 ] = 2;
	C[ 3 ] = 4;
	const v = new Float64Array( [ 1.0, 0.5 ] );
	const WORK = new Float64Array( 2 );
	dlarf( 'left', 2, 2, v, 1, 0, 0.0, C, 1, 2, 0, WORK, 1, 0 );
	assertArrayClose( C, tc.C, 1e-14, 'C' );
});

test( 'dlarf: left 2x3', function t() {

	const tc = left_2x3;
	const C = new Float64Array( 6 );
	C[ 0 ] = 1;
	C[ 1 ] = 4;
	C[ 2 ] = 2;
	C[ 3 ] = 5;
	C[ 4 ] = 3;
	C[ 5 ] = 6;
	const v = new Float64Array( [ 1.0, 2.0 ] );
	const WORK = new Float64Array( 3 );
	dlarf( 'left', 2, 3, v, 1, 0, 0.8, C, 1, 2, 0, WORK, 1, 0 );
	assertArrayClose( C, tc.C, 1e-14, 'C' );
});

test( 'dlarf: left with negative strideV', function t() {

	const C = new Float64Array( 9 );
	C[ 0 ] = 1;
	C[ 1 ] = 4;
	C[ 2 ] = 7;
	C[ 3 ] = 2;
	C[ 4 ] = 5;
	C[ 5 ] = 8;
	C[ 6 ] = 3;
	C[ 7 ] = 6;
	C[ 8 ] = 9;
	const v = new Float64Array( [ 0.25, 0.5, 1.0 ] );
	const WORK = new Float64Array( 3 );
	const tc = left_3x3;
	dlarf( 'left', 3, 3, v, -1, 2, 1.5, C, 1, 3, 0, WORK, 1, 0 );
	assertArrayClose( C, tc.C, 1e-14, 'C' );
});

test( 'dlarf: left with negative strideV and trailing zeros (lines 58-60)', function t() { // eslint-disable-line max-len

	const C = new Float64Array( 5 * 3 );
	C[ 0 ] = 1;
	C[ 1 ] = 2;
	C[ 2 ] = 3;
	C[ 3 ] = 4;
	C[ 4 ] = 5;
	C[ 5 ] = 6;
	C[ 6 ] = 7;
	C[ 7 ] = 8;
	C[ 8 ] = 9;
	C[ 9 ] = 10;
	C[ 10 ] = 11;
	C[ 11 ] = 12;
	C[ 12 ] = 13;
	C[ 13 ] = 14;
	C[ 14 ] = 15;
	const v = new Float64Array( [ 0.0, 0.0, 0.25, 0.5, 1.0 ] );
	const WORK = new Float64Array( 3 );
	const C2 = new Float64Array( C );
	const v2 = new Float64Array( [ 1.0, 0.5, 0.25, 0.0, 0.0 ] );
	const WORK2 = new Float64Array( 3 );
	dlarf( 'left', 5, 3, v2, 1, 0, 1.5, C2, 1, 5, 0, WORK2, 1, 0 );
	dlarf( 'left', 5, 3, v, -1, 4, 1.5, C, 1, 5, 0, WORK, 1, 0 );
	assertArrayClose( C, C2, 1e-14, 'C negative stride with trailing zeros' );
});

test( 'dlarf: negative strideV with v(1) = 0 matches the positive stride', function t() {
	// Logical v = [ 0, 0.5, 0.25 ]: the lastv scan must start at logical
	// element lastv, not at offsetV (logical element 1), whatever the sign
	const C0 = [ 1, 4, 7, 2, 5, 8, 3, 6, 9 ];
	const C1 = new Float64Array( C0 );
	const C2 = new Float64Array( C0 );
	dlarf( 'left', 3, 3, new Float64Array( [ 0.0, 0.5, 0.25 ] ), 1, 0, 1.5, C1, 1, 3, 0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	dlarf( 'left', 3, 3, new Float64Array( [ 0.25, 0.5, 0.0 ] ), -1, 2, 1.5, C2, 1, 3, 0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( C2, C1, 1e-15, 'C' );
	assertArrayClose( [ C1[ 2 ] ], [ 7 - ( 1.5 * 0.25 * ( ( 0.5 * 4 ) + ( 0.25 * 7 ) ) ) ], 1e-15, 'C(3,1)' ); // eslint-disable-line max-len
});

test( 'dlarf: rows of C facing trailing zeros of v are never read, and nothing past v is read', function t() {
	// v = [ 1, 1, 0 ] and tau = 1 give H = I - v*v^T, which maps rows 1 and 2 of C to -C(2,:) and -C(1,:) exactly and leaves row 3 alone. Row 3 of C is NaN (a trimmed row is never read) and v is followed by a zero (the scan starts at v(3), not past it):
	const v = new Float64Array( [ 1.0, 1.0, 0.0, 0.0 ] );
	const C = new Float64Array( [ 1.0, 3.0, NaN, -2.0, 4.0, NaN ] );
	dlarf( 'left', 3, 2, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( C.slice( 0, 2 ) ), [ -3.0, -1.0 ], 'column 1' );
	assert.deepStrictEqual( Array.from( C.slice( 3, 5 ) ), [ -4.0, 2.0 ], 'column 2' );
	assert.ok( Number.isNaN( C[ 2 ] ) && Number.isNaN( C[ 5 ] ), 'row 3 untouched' );
});
