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

// VARIABLES //

const EPS = 2.220446049250313e-16;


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

/**
* Asserts that an error-bound estimate agrees with the reference within a factor of 2.
*
* Error bounds and backward errors measure rounding error, so they inherit the
* summation-order differences of the JS kernels (ticket 0133) and are not
* bit-exact; a relative tolerance is too strict and max(|expected|, 1) checked
* nothing (ticket 0145). A factor of 2 still fails a wrong formula or scaling.
* A bound below eps is compared only as staying below eps.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {string} msg - assertion message
*/
function assertBoundClose( actual, expected, msg ) {
	// Below eps a bound measures a residual at rounding level, and its value is
	// noise: only its staying below eps carries meaning (ticket 0145).
	if ( Math.abs( expected ) < EPS ) {
		assert.ok( Math.abs( actual ) < EPS, msg + ': expected below eps (' + expected + '), got ' + actual );
		return;
	}
	assert.ok( actual / expected >= 0.5 && actual / expected <= 2.0, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that each error-bound estimate in an array agrees with the reference within a factor of 2 (tickets 0133, 0145).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertBoundsClose( actual, expected, msg ) {
	var i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertBoundClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
	assertArrayClose( toArray( s ), tc.s, 1e-10, 's' );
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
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
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( toArray( X ), tc.x, 1e-10, 'x' );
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
