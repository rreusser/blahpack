
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zposvx from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_e from './fixtures/fact_e.json' with { type: 'json' };
import fact_f from './fixtures/fact_f.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import fact_e_lower from './fixtures/fact_e_lower.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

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
* Helper to call zposvx with standard workspace allocation.
*
* Collects INFO (return value), `equed[ 0 ]` and `rcond[ 0 ]` into an object.
*/
function callZposvx( fact, uplo, N, nrhs, A, AF, equed, s, B, X, FERR, BERR ) {
	const WORK = new Complex128Array( Math.max( 2 * N, 1 ) );
	const RWORK = new Float64Array( Math.max( N, 1 ) );
	const rcond = new Float64Array( 1 );
	const eq = [ equed ];
	const info = zposvx( fact, uplo, N, nrhs,
		A, 1, N, 0,
		AF, 1, N, 0,
		eq, s, 1, 0,
		B, 1, N, 0,
		X, 1, N, 0,
		rcond,
		FERR, 1, 0,
		BERR, 1, 0,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	return {
		'info': info,
		'equed': eq[ 0 ],
		'rcond': rcond[ 0 ]
	};
}

// FUNCTIONS (ERROR BOUNDS) //

const EPS = 2.220446049250313e-16; // double-precision machine epsilon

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
* Asserts that each entry of an array of error-bound estimates agrees with the reference within a factor of 2 (tickets 0133, 0145).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertBoundArrayClose( actual, expected, msg ) {
	var i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertBoundClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'zposvx: fact_N_upper', function t() {
	const tc = fact_n_upper;
	// A = [[4, 1+i, 0], [1-i, 3, 1], [0, 1, 2]]
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 5, 1, 5, -1, 3, 0 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, 'none', 'equed' );
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-10, 'x' );
	assertBoundArrayClose( Array.from( FERR ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( Array.from( BERR ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zposvx: fact_N_lower', function t() {
	const tc = fact_n_lower;
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 5, 1, 5, -1, 3, 0 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'not-factored', 'lower', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, 'none', 'equed' );
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-10, 'x' );
});

test( 'zposvx: fact_E', function t() {
	const tc = fact_e;
	// Poorly scaled HPD
	const A = new Complex128Array( [
		100, 0, 1, -1, 0.1, 0,
		1, 1, 1, 0, 0.05, -0.05,
		0.1, 0, 0.05, 0.05, 0.01, 0
	] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 101.1, 1.0, 1.05, -0.95, 0.16, -0.05 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'equilibrate', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	// Equilibration path: rcond and solution differ slightly between implementations
	// due to different internal rounding in the condition estimator
	assertClose( result.rcond, tc.rcond, 0.15, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-3, 'x' );
	if ( tc.s ) {
		assertArrayClose( Array.from( s ), tc.s, 1e-10, 's' );
	}
});

test( 'zposvx: fact_F', function t() {
	const tc = fact_f;
	// First solve with FACT='N' to get the factorization
	let A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	let B = new Complex128Array( [ 5, 1, 5, -1, 3, 0 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	callZposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );

	// Now use FACT='F' with different RHS
	A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	B = new Complex128Array( [ 1, 0, 2, 1, 3, 0 ] );
	const result = callZposvx( 'factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-10, 'x' );
});

test( 'zposvx: not_posdef', function t() {
	const tc = not_posdef;
	const A = new Complex128Array( [
		1, 0, 2, 0, 3, 0,
		2, 0, -1, 0, 4, 0,
		3, 0, 4, 0, 5, 0
	] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assertClose( result.rcond, tc.rcond, 1e-14, 'rcond' );
});

test( 'zposvx: n_zero', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const AF = new Complex128Array( 1 );
	const s = new Float64Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'not-factored', 'upper', 0, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
});

test( 'zposvx: multi_rhs', function t() {
	const tc = multi_rhs;
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 5, 1, 5, -1, 3, 0, 1, 0, 2, 1, 3, 0 ] );
	const X = new Complex128Array( 6 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const result = callZposvx( 'not-factored', 'upper', 3, 2, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assertClose( result.rcond, tc.rcond, 1e-10, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-10, 'x' );
	assertBoundArrayClose( Array.from( FERR ), tc.ferr, 'ferr' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( Array.from( BERR ), tc.berr, 'berr' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zposvx: fact_E_lower', function t() {
	const tc = fact_e_lower;
	const A = new Complex128Array( [
		100, 0, 1, -1, 0.1, 0,
		1, 1, 1, 0, 0.05, -0.05,
		0.1, 0, 0.05, 0.05, 0.01, 0
	] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const B = new Complex128Array( [ 101.1, 1.0, 1.05, -0.95, 0.16, -0.05 ] );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const result = callZposvx( 'equilibrate', 'lower', 3, 1, A, AF, 'none', s, B, X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	// Equilibration path: rcond and solution differ slightly between implementations
	assertClose( result.rcond, tc.rcond, 0.15, 'rcond' );
	assertArrayClose( Array.from( reinterpret( X, 0 ) ), tc.x, 1e-3, 'x' );
});

test( 'zposvx: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// A is I with the factor -I, already equilibrated and factored, so the solve leaves signed zeros in X (refinement makes no correction); gfortran scales by the complex ( s, +0 ).
	const Z = [ 1, -0, -0, -1, -0, 1, -1, -0, 2, -3, -0, -2 ];
	const r = new Float64Array( [ 0.5, 4.0, 2.0 ] );
	const WORK = new Complex128Array( 20 );
	const RWORK = new Float64Array( 20 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const rcond = new Float64Array( 1 );
	let equed;
	let info;
	let B;
	let X;

	B = new Complex128Array( Z );
	X = new Complex128Array( 6 );
	equed = [ 'yes' ];
	info = zposvx( 'factored', 'upper', 3, 2, new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ), 1, 3, 0, new Complex128Array( [ -1, -0, -0, -0, -0, -0, -0, -0, -1, -0, -0, -0, -0, -0, -0, -0, -1, -0 ] ), 1, 3, 0, equed, r, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info );
	assertReference( reinterpret( B, 0 ), signed_zeros.b, 'b' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x, 'x' );
});
