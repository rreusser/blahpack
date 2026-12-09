/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpoequ from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import diagonal_varied from './fixtures/diagonal_varied.json' with { type: 'json' };
import non_positive_diag from './fixtures/non_positive_diag.json' with { type: 'json' };
import zero_diag from './fixtures/zero_diag.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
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

test( 'dpoequ: basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = basic;
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 9.0, 1.0, 0.5, 1.0, 16.0 ]);
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpoequ: diagonal_varied', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = diagonal_varied;
	const A = new Float64Array([ 100.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.25 ]);
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpoequ: non_positive_diag', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = non_positive_diag;
	const A = new Float64Array([ 4.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 9.0 ]);
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpoequ: zero_diag', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = zero_diag;
	const A = new Float64Array([ 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 9.0 ]);
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'dpoequ: n_zero', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const result = dpoequ( 0, A, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dpoequ: n_one', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = n_one;
	const A = new Float64Array([ 25.0 ]);
	const s = new Float64Array( 1 );
	const result = dpoequ( 1, A, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpoequ: identity', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );

	const tc = identity;
	const A = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]);
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( toArray( s ), tc.s, 1e-14, 's' );
});

test( 'dpoequ: NaN on the diagonal, first and third, is skipped by MIN and MAX', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag;
	const s = new Float64Array( 4 );
	let i;
	const result = dpoequ( 4, new Float64Array( [ NaN, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, NaN, 0.0, 0.0, 0.0, 0.0, 9.0 ] ), 1, 4, 0, s, 1, 0, scond, amax );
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

test( 'dpoequ: NaN first, then a negative diagonal entry: info is its index', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag_nonpos;
	const s = new Float64Array( 3 );
	const result = dpoequ( 3, new Float64Array( [ NaN, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 4.0 ] ), 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});
