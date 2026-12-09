/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dppequ from './../lib/strided.js';

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import non_positive_upper from './fixtures/non_positive_upper.json' with { type: 'json' };
import zero_diag_lower from './fixtures/zero_diag_lower.json' with { type: 'json' };
import identity_upper from './fixtures/identity_upper.json' with { type: 'json' };
import diagonal_varied_lower from './fixtures/diagonal_varied_lower.json' with { type: 'json' };
import non_positive_first from './fixtures/non_positive_first.json' with { type: 'json' };
import non_positive_last from './fixtures/non_positive_last.json' with { type: 'json' };
import upper_nan_diag from './fixtures/upper_nan_diag.json' with { type: 'json' };
import lower_nan_diag from './fixtures/lower_nan_diag.json' with { type: 'json' };
import nan_diag_nonpos from './fixtures/nan_diag_nonpos.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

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
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'dppequ is a function', function t() {
	assert.equal( typeof dppequ, 'function' );
});

test( 'dppequ: upper_basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = upper_basic;
	const ap = new Float64Array( [ 4.0, 1.0, 9.0, 0.5, 2.0, 16.0, 0.3, 1.5, 3.0, 25.0 ] ); // eslint-disable-line max-len
	const s = new Float64Array( 4 );
	const result = dppequ( 'upper', 4, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dppequ: lower_basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = lower_basic;
	const ap = new Float64Array( [ 4.0, 1.0, 0.5, 0.3, 9.0, 2.0, 1.5, 16.0, 3.0, 25.0 ] ); // eslint-disable-line max-len
	const s = new Float64Array( 4 );
	const result = dppequ( 'lower', 4, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dppequ: n_zero', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_zero;
	const ap = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const result = dppequ( 'upper', 0, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dppequ: n_one', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_one;
	const ap = new Float64Array( [ 49.0 ] );
	const s = new Float64Array( 1 );
	const result = dppequ( 'upper', 1, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dppequ: non_positive_upper', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_upper;
	const ap = new Float64Array( [ 4.0, 1.0, -1.0, 0.5, 2.0, 9.0 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'upper', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dppequ: zero_diag_lower', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = zero_diag_lower;
	const ap = new Float64Array( [ 4.0, 1.0, 0.5, 0.0, 2.0, 9.0 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'lower', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dppequ: identity_upper', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = identity_upper;
	const ap = new Float64Array( [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'upper', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dppequ: diagonal_varied_lower', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = diagonal_varied_lower;
	const ap = new Float64Array( [ 100.0, 5.0, 2.0, 1.0, 0.1, 0.25 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'lower', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dppequ: non_positive_first', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_first;
	const ap = new Float64Array( [ -2.0, 1.0, 0.5, 4.0, 2.0, 9.0 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'lower', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dppequ: non_positive_last', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_last;
	const ap = new Float64Array( [ 4.0, 1.0, 9.0, 0.5, 2.0, -3.0 ] );
	const s = new Float64Array( 3 );
	const result = dppequ( 'upper', 3, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dppequ: non-unit stride for s', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const ap = new Float64Array( [ 4.0, 1.0, 9.0, 0.5, 2.0, 16.0 ] );
	const s = new Float64Array( 6 );
	const result = dppequ( 'upper', 3, ap, 1, 0, s, 2, 0, scond, amax );
	assert.equal( result, 0, 'info' );
	assertClose( s[ 0 ], 1.0 / Math.sqrt( 4.0 ), 1e-14, 's[0]' );
	assertClose( s[ 2 ], 1.0 / Math.sqrt( 9.0 ), 1e-14, 's[2]' );
	assertClose( s[ 4 ], 1.0 / Math.sqrt( 16.0 ), 1e-14, 's[4]' );
});

test( 'dppequ: offset for AP', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const ap = new Float64Array( [ 999.0, 999.0, 999.0, 25.0, 7.0, 36.0 ] );
	const s = new Float64Array( 2 );
	const result = dppequ( 'upper', 2, ap, 1, 3, s, 1, 0, scond, amax );
	assert.equal( result, 0, 'info' );
	assertClose( s[ 0 ], 1.0 / Math.sqrt( 25.0 ), 1e-14, 's[0]' );
	assertClose( s[ 1 ], 1.0 / Math.sqrt( 36.0 ), 1e-14, 's[1]' );
	assertClose( amax[ 0 ], 36.0, 1e-14, 'amax' );
	assertClose( scond[ 0 ], Math.sqrt( 25.0 ) / Math.sqrt( 36.0 ), 1e-14, 'scond' ); // eslint-disable-line max-len
});

test( 'dppequ: offset for s', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const ap = new Float64Array( [ 9.0, 3.0, 16.0 ] );
	const s = new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const result = dppequ( 'lower', 2, ap, 1, 0, s, 1, 2, scond, amax );
	assert.equal( result, 0, 'info' );
	assertClose( s[ 2 ], 1.0 / Math.sqrt( 9.0 ), 1e-14, 's[2]' );
	assertClose( s[ 3 ], 1.0 / Math.sqrt( 16.0 ), 1e-14, 's[3]' );
});

test( 'dppequ: N=1 lower', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const ap = new Float64Array( [ 25.0 ] );
	const s = new Float64Array( 1 );
	const result = dppequ( 'lower', 1, ap, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, 0, 'info' );
	assertClose( s[ 0 ], 1.0 / Math.sqrt( 25.0 ), 1e-14, 's[0]' );
	assertClose( scond[ 0 ], 1.0, 1e-14, 'scond' );
	assertClose( amax[ 0 ], 25.0, 1e-14, 'amax' );
});

test( 'dppequ: NaN on the diagonal, first and third, is skipped by MIN and MAX (upper)', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = upper_nan_diag;
	const s = new Float64Array( 4 );
	let i;
	const result = dppequ( 'upper', 4, new Float64Array( [ NaN, 0.0, 4.0, 0.0, 0.0, NaN, 0.0, 0.0, 0.0, 9.0 ] ), 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.equal( scond[ 0 ], tc.scond, 'scond' );
	for ( i = 0; i < tc.s.length; i++ ) {
		if ( tc.s_nan[ i ] ) {
			assert.ok( Number.isNaN( s[ i ] ), 's[' + i + '] is NaN' );
		} else {
			assert.equal( s[ i ], tc.s[ i ], 's[' + i + ']' );
		}
	}
});

test( 'dppequ: NaN on the diagonal, first and third, is skipped by MIN and MAX (lower)', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = lower_nan_diag;
	const s = new Float64Array( 4 );
	let i;
	const result = dppequ( 'lower', 4, new Float64Array( [ NaN, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, NaN, 0.0, 9.0 ] ), 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.equal( scond[ 0 ], tc.scond, 'scond' );
	for ( i = 0; i < tc.s.length; i++ ) {
		if ( tc.s_nan[ i ] ) {
			assert.ok( Number.isNaN( s[ i ] ), 's[' + i + '] is NaN' );
		} else {
			assert.equal( s[ i ], tc.s[ i ], 's[' + i + ']' );
		}
	}
});

test( 'dppequ: NaN first, then a negative diagonal entry: info is its index (lower)', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag_nonpos;
	const s = new Float64Array( 3 );
	const result = dppequ( 'lower', 3, new Float64Array( [ NaN, 0.0, 0.0, -1.0, 0.0, 4.0 ] ), 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});
