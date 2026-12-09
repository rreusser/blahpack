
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
import fact_f_equed_y from './fixtures/fact_f_equed_y.json' with { type: 'json' };
import bad_scale_zero from './fixtures/bad_scale_zero.json' with { type: 'json' };
import bad_scale_neg from './fixtures/bad_scale_neg.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_fact_e from './fixtures/nrhs_zero_fact_e.json' with { type: 'json' };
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
	assertArrayEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( Array.from( BERR ), tc.berr, 'berr' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
	if ( tc.s ) {
		assertArrayEqual( Array.from( s ), tc.s, 's' );
	}
});

test( 'zposvx: fact_F with equed = yes (SCOND from S scales FERR)', function t() {
	const tc = fact_f_equed_y;
	const A = new Complex128Array( [
		100, 0, 1, -1, 0.1, 0,
		1, 1, 1, 0, 0.05, -0.05,
		0.1, 0, 0.05, 0.05, 0.01, 0
	] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	let X = new Complex128Array( 3 );

	// Equilibrate and factor first; A then holds diag(S)*A*diag(S), as fact = 'factored' with equed = 'yes' requires
	callZposvx( 'equilibrate', 'upper', 3, 1, A, AF, 'none', s, new Complex128Array( [ 101.1, 1.0, 1.05, -0.95, 0.16, -0.05 ] ), X, FERR, BERR );
	X = new Complex128Array( 3 );
	const result = callZposvx( 'factored', 'upper', 3, 1, A, AF, 'yes', s, new Complex128Array( [ 1.0, 2.0, 2.0, -1.0, 3.0, 0.5 ] ), X, FERR, BERR );
	assert.equal( result.info, tc.info, 'info' );
	assert.equal( result.equed, tc.equed, 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
	assertArrayEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( Array.from( BERR ), tc.berr, 'berr' );
	assertArrayEqual( Array.from( s ), tc.s, 's' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
	assertArrayEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( Array.from( BERR ), tc.berr, 'berr' );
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
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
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

/**
* Factors the 3-by-3 test matrix, then calls zposvx with `fact = 'factored'`, `equed = 'yes'` and the given scale factors, with X, FERR, BERR and RCOND preset to the sentinel -7.
*
* @private
* @param {Array<number>} sv - scale factors
* @param {Object} tc - fixture
*/
function checkBadScale( sv, tc ) {
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	let rcond;
	let equed;
	let FERR;
	let BERR;
	let info;
	let afv;
	let B;
	let X;
	let s;

	callZposvx( 'not-factored', 'upper', 3, 1, A, AF, 'none', new Float64Array( 3 ), new Complex128Array( [ 5, 1, 5, -1, 3, 0 ] ), new Complex128Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	afv = Array.from( reinterpret( AF, 0 ) );
	s = new Float64Array( sv );
	B = new Complex128Array( [ 5, 1, 5, -1, 3, 0 ] );
	X = new Complex128Array( [ -7, -7, -7, -7, -7, -7 ] );
	FERR = new Float64Array( [ -7 ] );
	BERR = new Float64Array( [ -7 ] );
	rcond = new Float64Array( [ -7 ] );
	equed = [ 'yes' ];
	info = zposvx( 'factored', 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, equed, s, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( equed[ 0 ], 'yes', 'equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( X, 0 ) ), tc.x, 'x' );
	assertArrayEqual( Array.from( reinterpret( B, 0 ) ), tc.b, 'b' );
	assertArrayEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( Array.from( BERR ), tc.berr, 'berr' );
	assertArrayEqual( Array.from( s ), sv, 's' );
	assertArrayEqual( Array.from( reinterpret( AF, 0 ) ), afv, 'AF' );
}

test( 'zposvx: bad_scale_zero (a zero scale factor returns INFO = -10 and touches nothing; ticket 0165)', function t() {
	checkBadScale( [ 1.0, 0.0, 1.0 ], bad_scale_zero );
});

test( 'zposvx: bad_scale_neg (a negative scale factor returns INFO = -10 and touches nothing; ticket 0165)', function t() {
	checkBadScale( [ 1.0, 2.0, -0.5 ], bad_scale_neg );
});

test( 'zposvx: nrhs_zero (no quick return: still factors A and computes RCOND; ticket 0039)', function t() {
	const tc = nrhs_zero;
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ] );
	const AF = new Complex128Array( 9 );
	const result = callZposvx( 'not-factored', 'upper', 3, 0, A, AF, 'none', new Float64Array( 3 ), new Complex128Array( 3 ), new Complex128Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	assert.strictEqual( result.info, tc.info, 'info' );
	assert.strictEqual( result.equed, 'none', 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( reinterpret( AF, 0 ) ), tc.af, 'af' );
});

test( 'zposvx: nrhs_zero_fact_e (no quick return: equilibrates, factors and computes RCOND; ticket 0039)', function t() {
	const tc = nrhs_zero_fact_e;
	const A = new Complex128Array( [
		100, 0, 1, -1, 0.1, 0,
		1, 1, 1, 0, 0.05, -0.05,
		0.1, 0, 0.05, 0.05, 0.01, 0
	] );
	const AF = new Complex128Array( 9 );
	const s = new Float64Array( 3 );
	const result = callZposvx( 'equilibrate', 'upper', 3, 0, A, AF, 'none', s, new Complex128Array( 3 ), new Complex128Array( 3 ), new Float64Array( 1 ), new Float64Array( 1 ) ); // eslint-disable-line max-len
	assert.strictEqual( result.info, tc.info, 'info' );
	assert.strictEqual( result.equed, 'yes', 'equed' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( s ), tc.s, 's' );
	assertArrayEqual( Array.from( reinterpret( A, 0 ) ), tc.a, 'a' );
	assertArrayEqual( Array.from( reinterpret( AF, 0 ) ), tc.af, 'af' );
});

test( 'zposvx: n_zero_nrhs2 (N = 0 sets RCOND = 1 and FERR = BERR = 0; ticket 0039)', function t() {
	const tc = n_zero_nrhs2;
	const FERR = new Float64Array( [ -7, -7 ] );
	const BERR = new Float64Array( [ -7, -7 ] );
	const result = callZposvx( 'not-factored', 'upper', 0, 2, new Complex128Array( 1 ), new Complex128Array( 1 ), 'none', new Float64Array( 1 ), new Complex128Array( 1 ), new Complex128Array( 1 ), FERR, BERR ); // eslint-disable-line max-len
	assert.strictEqual( result.info, tc.info, 'info' );
	assert.strictEqual( result.rcond, tc.rcond, 'rcond' );
	assertArrayEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( Array.from( BERR ), tc.berr, 'berr' );
});
