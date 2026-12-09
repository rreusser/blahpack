/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dposvx from './../lib/strided.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_e from './fixtures/fact_e.json' with { type: 'json' };
import fact_f from './fixtures/fact_f.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import fact_e_lower from './fixtures/fact_e_lower.json' with { type: 'json' };
import fact_f_equed_y from './fixtures/fact_f_equed_y.json' with { type: 'json' };
import bad_scale_zero from './fixtures/bad_scale_zero.json' with { type: 'json' };
import bad_scale_negative from './fixtures/bad_scale_negative.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_e from './fixtures/nrhs_zero_e.json' with { type: 'json' };
import n_zero_nrhs2 from './fixtures/n_zero_nrhs2.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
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
* Helper to call dposvx with standard workspace allocation.
*
* Collects INFO (return value), `equed[ 0 ]` and `rcond[ 0 ]` into an object.
*/
function callDposvx( fact, uplo, N, nrhs, A, AF, equed, s, B, X, FERR, BERR ) {
	const IWORK = new Int32Array( Math.max( N, 1 ) );
	const WORK = new Float64Array( Math.max( 3 * N, 1 ) );
	const rcond = new Float64Array( 1 );
	const eq = [ equed ];
	const info = dposvx( fact, uplo, N, nrhs, A, 1, N, 0, AF, 1, N, 0, eq, s, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'equed': eq[ 0 ],
		'rcond': rcond[ 0 ]
	};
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

test( 'dposvx: fact_N_upper', function t() {

	const tc = fact_n_upper;
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 5.5, 5.0, 3.5 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'dposvx: fact_N_lower', function t() {

	const tc = fact_n_lower;
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 5.5, 5.0, 3.5 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'not-factored', 'lower', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
});

test( 'dposvx: fact_E', function t() {

	const tc = fact_e;
	const A = new Float64Array([ 100.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.1, 0.05, 0.01 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 101.1, 1.05, 0.16 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'equilibrate', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
	assertArrayEqual( toArray( s ), tc.s, 's' );
});

test( 'dposvx: fact_F', function t() {
	let FERR, BERR, A, B, X;

	const tc = fact_f;
	A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	B = new Float64Array([ 5.5, 5.0, 3.5 ]);
	X = new Float64Array( 3 );
	FERR = new Float64Array( 1 );
	BERR = new Float64Array( 1 );
	callDposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	B = new Float64Array([ 1.0, 2.0, 3.0 ]);
	X = new Float64Array( 3 );
	FERR = new Float64Array( 1 );
	BERR = new Float64Array( 1 );
	const result = callDposvx( 'factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
});

test( 'dposvx: fact_F with equed = yes (SCOND from S scales FERR)', function t() {
	const tc = fact_f_equed_y;
	const A = new Float64Array([ 100.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.1, 0.05, 0.01 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	let X = new Float64Array( 3 );

	// Equilibrate and factor first; A then holds diag(S)*A*diag(S), as fact = 'factored' with equed = 'yes' requires
	callDposvx( 'equilibrate', 'upper', 3, 1, A, AF, 'none', s, new Float64Array([ 101.1, 1.05, 0.16 ]), X, FERR, BERR ); // eslint-disable-line max-len
	X = new Float64Array( 3 );
	const result = callDposvx( 'factored', 'upper', 3, 1, A, AF, 'yes', s, new Float64Array([ 1.0, 2.0, 3.0 ]), X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
	assertArrayEqual( toArray( s ), tc.s, 's' );
});

test( 'dposvx: not_posdef', function t() {

	const tc = not_posdef;
	const A = new Float64Array([ 1.0, 0.0, 0.0, 2.0, -1.0, 0.0, 3.0, 4.0, 5.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.rcond, tc.rcond, 'rcond' );
});

test( 'dposvx: n_zero', function t() {

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const AF = new Float64Array( 1 );
	const s = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'not-factored', 'upper', 0, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
});

test( 'dposvx: multi_rhs', function t() {

	const tc = multi_rhs;
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 5.5, 5.0, 3.5, 1.0, 2.0, 3.0 ]);
	const X = new Float64Array( 6 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const result = callDposvx( 'not-factored', 'upper', 3, 2, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'dposvx: fact_F_with_equed_Y', function t() {

	const A = new Float64Array([ 100.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.1, 0.05, 0.01 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 101.1, 1.05, 0.16 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	callDposvx( 'equilibrate', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	const A2 = new Float64Array([ 100.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.1, 0.05, 0.01 ]);
	const B2 = new Float64Array([ 101.1, 1.05, 0.16 ]);
	const X2 = new Float64Array( 3 );
	const FERR2 = new Float64Array( 1 );
	const BERR2 = new Float64Array( 1 );
	const r2 = callDposvx( 'factored', 'upper', 3, 1, A2, AF, 'yes', s, B2, X2, FERR2, BERR2 ); // eslint-disable-line max-len
	assert.equal( r2.info, 0, 'info' );
	assert.equal( r2.equed, 'yes', 'equed' );
	assert.ok( r2.rcond > 0, 'rcond > 0' );
});

test( 'dposvx: fact_E_lower', function t() {

	const tc = fact_e_lower;
	const A = new Float64Array([ 100.0, 1.0, 0.1, 0.0, 1.0, 0.05, 0.0, 0.0, 0.01 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Float64Array([ 101.1, 1.05, 0.16 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callDposvx( 'equilibrate', 'lower', 3, 1, A, AF, 'none', s, B, X, FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
});

test( 'dposvx: IWORK one element shorter than the declared N throws RangeError (ticket 0107)', function t() {
	const N = 3;
	const A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 4.0, 1.0, 0.0, 1.0, 4.0 ] );
	function call( IWORK, offsetIWork ) {
		return dposvx( 'not-factored', 'upper', N, 1, A, 1, N, 0, new Float64Array( N * N ), 1, N, 0, [ 'none' ], new Float64Array( N ), 1, 0, new Float64Array( [ 1.0, 2.0, 3.0 ] ), 1, N, 0, new Float64Array( N ), 1, N, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 3 * N ), 1, 0, IWORK, 1, offsetIWork ); // eslint-disable-line max-len
	}
	assert.throws( function short() {
		call( new Int32Array( N - 1 ), 0 );
	}, /IWORK array must have at least 3 elements from offset 0/ );
	assert.throws( function shortFromOffset() {
		call( new Int32Array( N ), 1 );
	}, /IWORK array must have at least 3 elements from offset 1/ );
	assert.doesNotThrow( function atMinimum() {
		call( new Int32Array( N + 1 ), 1 );
	});
});

/**
* Factors the 3x3 SPD test matrix, then calls the routine with `fact = 'factored'`, `equed = 'yes'` and the given scale factors, with sentinel outputs.
*
* @private
* @param {Object} tc - fixture
* @param {Array} sv - scale factors
*/
function checkBadScale( tc, sv ) {
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	callDposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, new Float64Array([ 5.5, 5.0, 3.5 ]), new Float64Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	const B = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const X = new Float64Array([ -7.0, -7.0, -7.0 ]);
	const FERR = new Float64Array([ -7.0 ]);
	const BERR = new Float64Array([ -7.0 ]);
	const rcond = new Float64Array([ -7.0 ]);
	const eq = [ 'yes' ];
	const info = dposvx( 'factored', 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, eq, new Float64Array( sv ), 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.equal( eq[ 0 ], 'yes', 'equed' );
	assert.equal( tc.equed, 'Y', 'reference equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assertArrayEqual( toArray( X ), tc.x, 'x' );
	assertArrayEqual( toArray( B ), tc.b, 'b' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
}

test( 'dposvx: bad_scale_zero (fact = factored, equed = yes, a zero scale factor returns -10 and touches nothing)', function t() {
	checkBadScale( bad_scale_zero, [ 1.0, 0.0, 1.0 ] );
});

test( 'dposvx: bad_scale_negative (a negative scale factor returns -10 and touches nothing)', function t() {
	checkBadScale( bad_scale_negative, [ 1.0, -2.0, 1.0 ] );
});

test( 'dposvx: nrhs_zero (no quick return: A is factored and RCOND computed)', function t() {
	const tc = nrhs_zero;
	const A = new Float64Array([ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const result = callDposvx( 'not-factored', 'upper', 3, 0, A, AF, 'none', s, new Float64Array( 3 ), new Float64Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, 'none', 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( AF ), tc.af, 'af' );
});

test( 'dposvx: nrhs_zero_E (no quick return: A is equilibrated, factored, and RCOND computed)', function t() {
	const tc = nrhs_zero_e;
	const A = new Float64Array([ 100.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.1, 0.05, 0.01 ]);
	const AF = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const result = callDposvx( 'equilibrate', 'upper', 3, 0, A, AF, 'none', s, new Float64Array( 3 ), new Float64Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, 'yes', 'equed' );
	assert.equal( tc.equed, 'Y', 'reference equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( AF ), tc.af, 'af' );
	assertArrayEqual( toArray( A ), tc.a, 'a' );
	assertArrayEqual( toArray( s ), tc.s, 's' );
});

test( 'dposvx: n_zero_nrhs2 (N = 0 sets RCOND = 1 and FERR = BERR = 0)', function t() {
	const tc = n_zero_nrhs2;
	const FERR = new Float64Array([ -7.0, -7.0 ]);
	const BERR = new Float64Array([ -7.0, -7.0 ]);
	const result = callDposvx( 'not-factored', 'upper', 0, 2, new Float64Array( 1 ), new Float64Array( 1 ), 'none', new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), FERR, BERR ); // eslint-disable-line max-len
	assert.equal( result.info, tc.info, 'info' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});
