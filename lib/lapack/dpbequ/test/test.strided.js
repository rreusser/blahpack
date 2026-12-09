/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpbequ from './../lib/strided.js';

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
import nan_diag from './fixtures/nan_diag.json' with { type: 'json' };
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

test( 'dpbequ is a function', function t() {
	assert.equal( typeof dpbequ, 'function' );
});

test( 'dpbequ: upper_basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = upper_basic;
	const AB = new Float64Array([
		0.0,
		0.0,
		4.0,   // col 1
		0.0,
		1.0,
		9.0,   // col 2
		0.5,
		2.0,
		16.0,  // col 3
		0.0,
		1.5,
		25.0   // col 4
	]);
	const s = new Float64Array( 4 );
	const result = dpbequ( 'upper', 4, 2, AB, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpbequ: lower_basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = lower_basic;
	const AB = new Float64Array([
		4.0,
		1.0,
		0.5,   // col 1
		9.0,
		2.0,
		0.0,   // col 2
		16.0,
		1.5,
		0.0,  // col 3
		25.0,
		0.0,
		0.0   // col 4
	]);
	const s = new Float64Array( 4 );
	const result = dpbequ( 'lower', 4, 2, AB, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpbequ: n_zero', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_zero;
	const AB = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const result = dpbequ( 'upper', 0, 0, AB, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dpbequ: n_one', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_one;
	const AB = new Float64Array([ 49.0 ]);
	const s = new Float64Array( 1 );
	const result = dpbequ( 'upper', 1, 0, AB, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpbequ: non_positive_upper', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_upper;
	const AB = new Float64Array([
		0.0,
		4.0,    // col 1
		1.0,
		-1.0,   // col 2
		0.5,
		9.0     // col 3
	]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'upper', 3, 1, AB, 1, 2, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpbequ: zero_diag_lower', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = zero_diag_lower;
	const AB = new Float64Array([
		4.0,
		1.0,   // col 1
		0.0,
		0.5,   // col 2
		9.0,
		0.0    // col 3
	]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'lower', 3, 1, AB, 1, 2, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpbequ: identity_upper', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = identity_upper;
	const AB = new Float64Array([
		0.0,
		1.0,   // col 1
		0.0,
		1.0,   // col 2
		0.0,
		1.0    // col 3
	]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'upper', 3, 1, AB, 1, 2, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpbequ: diagonal_varied_lower', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = diagonal_varied_lower;
	const AB = new Float64Array([ 100.0, 1.0, 0.25 ]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'lower', 3, 0, AB, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpbequ: non_positive_first', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_first;
	const AB = new Float64Array([ -2.0, 4.0, 9.0 ]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'lower', 3, 0, AB, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpbequ: non_positive_last', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_last;
	const AB = new Float64Array([ 4.0, 9.0, -3.0 ]);
	const s = new Float64Array( 3 );
	const result = dpbequ( 'upper', 3, 0, AB, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpbequ: NaN on the diagonal, first and third, is skipped by MIN and MAX (upper, kd = 1)', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag;
	const s = new Float64Array( 4 );
	let i;
	const result = dpbequ( 'upper', 4, 1, new Float64Array( [ 0.0, NaN, 0.0, 4.0, 0.0, NaN, 0.0, 9.0 ] ), 1, 2, 0, s, 1, 0, scond, amax );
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

test( 'dpbequ: NaN first, then a negative diagonal entry: info is its index (lower, kd = 1)', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag_nonpos;
	const s = new Float64Array( 3 );
	const result = dpbequ( 'lower', 3, 1, new Float64Array( [ NaN, 0.0, -1.0, 0.0, 4.0, 0.0 ] ), 1, 2, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});
