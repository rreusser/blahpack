/* eslint-disable no-restricted-syntax, max-lines, max-lines-per-function */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpptrf from '../../zpptrf/lib/base.js';
import zppsvx from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_f_upper from './fixtures/fact_f_upper.json' with { type: 'json' };
import fact_f_lower from './fixtures/fact_f_lower.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import fact_e_upper from './fixtures/fact_e_upper.json' with { type: 'json' };
import fact_e_lower from './fixtures/fact_e_lower.json' with { type: 'json' };
import fact_f_equed_y_upper from './fixtures/fact_f_equed_y_upper.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import multi_rhs_lower from './fixtures/multi_rhs_lower.json' with { type: 'json' };
import not_hpd from './fixtures/not_hpd.json' with { type: 'json' };
import fact_e_multi_rhs from './fixtures/fact_e_multi_rhs.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };
import bad_scale_zero from './fixtures/bad_scale_zero.json' with { type: 'json' };
import bad_scale_neg from './fixtures/bad_scale_neg.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_fact_e from './fixtures/nrhs_zero_fact_e.json' with { type: 'json' };
import n_zero_nrhs2 from './fixtures/n_zero_nrhs2.json' with { type: 'json' };

// VARIABLES //

// 3x3 HPD matrix data (interleaved real/imag):

// A = [10  3-i  1+2i;  3+i  8  2-i;  1-2i  2+i  6]
const AP_UPPER = [ 10, 0, 3, -1, 8, 0, 1, 2, 2, -1, 6, 0 ];
const AP_LOWER = [ 10, 0, 3, 1, 1, -2, 8, 0, 2, 1, 6, 0 ];
const B_1RHS = [ 1, 1, 2, -1, 3, 0.5 ];
const B_2RHS = [ 1, 1, 2, -1, 3, 0.5, 5, -2, -1, 3, 4, 1 ];

// FUNCTIONS //

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	let i;

	const out = [];
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Creates a Complex128Array from interleaved real/imaginary doubles.
*
* @private
* @param {Array} arr - interleaved real/imaginary values
* @returns {Complex128Array} complex array
*/
function c128( arr ) {
	return new Complex128Array( new Float64Array( arr ) );
}

/**
* Runs zppsvx with FACT='not-factored' or 'equilibrate'.
*
* @private
* @param {string} fact - 'not-factored' or 'equilibrate'
* @param {string} uplo - 'upper' or 'lower'
* @param {number} N - order
* @param {number} nrhs - number of RHS
* @param {Array} apData - interleaved packed matrix data
* @param {Array} bData - interleaved RHS data
* @returns {Object} result
*/
function runCase( fact, uplo, N, nrhs, apData, bData ) {
	const equed = [ 'none' ];
	const RWORK = new Float64Array( N );
	const rcond = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 * N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );

	const nAP = ( N * ( N + 1 ) / 2 ) | 0;
	const AFP = new Complex128Array( nAP );
	const X = new Complex128Array( N * nrhs );
	const AP = c128( apData );
	const S = new Float64Array( N );
	const B = c128( bData );

	const info = zppsvx( fact, uplo, N, nrhs, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': toArray( reinterpret( X, 0 ) ),
		'afp': toArray( reinterpret( AFP, 0 ) ),
		'rcond': rcond[ 0 ],
		'ferr': toArray( FERR ),
		'berr': toArray( BERR ),
		's': toArray( S ),
		'equed': equed[ 0 ]
	};
}

// TESTS //

test( 'zppsvx is a function', function t() {
	assert.equal( typeof zppsvx, 'function' );
});

test( 'zppsvx: fact_n_upper', function t() {
	const tc = fact_n_upper;
	const r = runCase( 'not-factored', 'upper', 3, 1, AP_UPPER, B_1RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.afp, tc.afp, 'afp' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
	assert.equal( r.equed, 'none', 'equed' );
});

test( 'zppsvx: fact_n_lower', function t() {
	const tc = fact_n_lower;
	const r = runCase( 'not-factored', 'lower', 3, 1, AP_LOWER, B_1RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.afp, tc.afp, 'afp' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
	assert.equal( r.equed, 'none', 'equed' );
});

test( 'zppsvx: fact_f_upper', function t() {
	const RWORK = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const equed = [ 'none' ];
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );

	const tc = fact_f_upper;
	const AP = c128( AP_UPPER );
	const AFP = new Complex128Array( AP.buffer.slice( 0 ) );
	zpptrf( 'upper', 3, AFP, 1, 0 );
	const B = c128( B_1RHS );
	const X = new Complex128Array( 3 );
	const S = new Float64Array( 3 );

	const info = zppsvx( 'factored', 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zppsvx: fact_f_lower', function t() {
	const RWORK = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const equed = [ 'none' ];
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );

	const tc = fact_f_lower;
	const AP = c128( AP_LOWER );
	const AFP = new Complex128Array( AP.buffer.slice( 0 ) );
	zpptrf( 'lower', 3, AFP, 1, 0 );
	const B = c128( B_1RHS );
	const X = new Complex128Array( 3 );
	const S = new Float64Array( 3 );

	const info = zppsvx( 'factored', 'lower', 3, 1, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zppsvx: n_zero', function t() {
	const RWORK = new Float64Array( 1 );
	const rcond = new Float64Array( 1 );
	const equed = [ 'none' ];
	const WORK = new Complex128Array( 2 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const AFP = new Complex128Array( 1 );
	const AP = new Complex128Array( 1 );
	const S = new Float64Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );

	const info = zppsvx( 'not-factored', 'upper', 0, 1, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, 0, 0, X, 1, 0, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'zppsvx: n_one_upper', function t() {
	const tc = n_one_upper;
	const r = runCase( 'not-factored', 'upper', 1, 1, [ 4, 0 ], [ 8, 4 ] );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
});

test( 'zppsvx: fact_e_upper', function t() {
	const tc = fact_e_upper;
	const r = runCase( 'equilibrate', 'upper', 3, 1, AP_UPPER, B_1RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.afp, tc.afp, 'afp' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
	assert.deepStrictEqual( r.s, tc.s, 's' );
});

test( 'zppsvx: fact_e_lower', function t() {
	const tc = fact_e_lower;
	const r = runCase( 'equilibrate', 'lower', 3, 1, AP_LOWER, B_1RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.afp, tc.afp, 'afp' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
	assert.deepStrictEqual( r.s, tc.s, 's' );
});

test( 'zppsvx: fact_f_equed_y_upper', function t() {
	const RWORK = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const equed = [ 'yes' ];
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );

	const tc = fact_f_equed_y_upper;

	// s(i) = 1/sqrt(diag(i))
	const S = new Float64Array( [ 1.0 / Math.sqrt( 10.0 ), 1.0 / Math.sqrt( 8.0 ), 1.0 / Math.sqrt( 6.0 ) ] ); // eslint-disable-line max-len

	const AP = c128( AP_UPPER );
	const apv = reinterpret( AP, 0 );

	// Equilibrate AP manually: afp(i,j) = s(i)*ap(i,j)*s(j)
	const AFP = new Complex128Array( 6 );
	const afpv = reinterpret( AFP, 0 );
	afpv[ 0 ] = S[ 0 ] * apv[ 0 ] * S[ 0 ];
	afpv[ 1 ] = 0.0;
	afpv[ 2 ] = S[ 0 ] * apv[ 2 ] * S[ 1 ];
	afpv[ 3 ] = S[ 0 ] * apv[ 3 ] * S[ 1 ];
	afpv[ 4 ] = S[ 1 ] * apv[ 4 ] * S[ 1 ];
	afpv[ 5 ] = 0.0;
	afpv[ 6 ] = S[ 0 ] * apv[ 6 ] * S[ 2 ];
	afpv[ 7 ] = S[ 0 ] * apv[ 7 ] * S[ 2 ];
	afpv[ 8 ] = S[ 1 ] * apv[ 8 ] * S[ 2 ];
	afpv[ 9 ] = S[ 1 ] * apv[ 9 ] * S[ 2 ];
	afpv[ 10 ] = S[ 2 ] * apv[ 10 ] * S[ 2 ];
	afpv[ 11 ] = 0.0;
	zpptrf( 'upper', 3, AFP, 1, 0 );

	// Equilibrate b: b_eq(i) = s(i)*b(i)
	const B = new Complex128Array( 3 );
	const Bv = reinterpret( B, 0 );
	Bv[ 0 ] = S[ 0 ] * 1.0;
	Bv[ 1 ] = S[ 0 ] * 1.0;
	Bv[ 2 ] = S[ 1 ] * 2.0;
	Bv[ 3 ] = S[ 1 ] * ( -1.0 );
	Bv[ 4 ] = S[ 2 ] * 3.0;
	Bv[ 5 ] = S[ 2 ] * 0.5;

	const X = new Complex128Array( 3 );

	const info = zppsvx( 'factored', 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( toArray( reinterpret( X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zppsvx: multi_rhs', function t() {
	const tc = multi_rhs;
	const r = runCase( 'not-factored', 'upper', 3, 2, AP_UPPER, B_2RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
});

test( 'zppsvx: multi_rhs_lower', function t() {
	const tc = multi_rhs_lower;
	const r = runCase( 'not-factored', 'lower', 3, 2, AP_LOWER, B_2RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
});

test( 'zppsvx: not_hpd', function t() {
	const tc = not_hpd;
	const r = runCase( 'not-factored', 'upper', 2, 1, [ 1, 0, 2, 1, 1, 0 ], [ 1, 0, 2, 0 ] ); // eslint-disable-line max-len
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.rcond, tc.rcond, 'rcond' );
});

test( 'zppsvx: fact_e_multi_rhs', function t() {
	const tc = fact_e_multi_rhs;
	const r = runCase( 'equilibrate', 'upper', 3, 2, AP_UPPER, B_2RHS );
	assert.equal( r.info, tc.info, 'info' );
	assert.deepStrictEqual( r.x, tc.x, 'x' );
	assert.deepStrictEqual( r.berr, tc.berr, 'berr' );
	assert.deepStrictEqual( r.s, tc.s, 's' );
});

test( 'zppsvx: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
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
	info = zppsvx( 'factored', 'upper', 3, 2, new Complex128Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0 ] ), 1, 0, new Complex128Array( [ -1, -0, -0, -0, -1, -0, -0, -0, -0, -0, -1, -0 ] ), 1, 0, equed, r, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info );
	assertReference( reinterpret( B, 0 ), signed_zeros.b, 'b' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x, 'x' );
});

/**
* Calls zppsvx with `fact = 'factored'`, `equed = 'yes'` and the given scale factors on the factored 3-by-3 upper packed matrix, with X, FERR, BERR and RCOND preset to the sentinel -7.
*
* @private
* @param {Array<number>} sv - scale factors
* @param {Object} tc - fixture
*/
function checkBadScale( sv, tc ) {
	const AP = c128( AP_UPPER );
	const AFP = c128( AP_UPPER );
	const S = new Float64Array( sv );
	const B = c128( B_1RHS );
	const X = c128( [ -7, -7, -7, -7, -7, -7 ] );
	const FERR = new Float64Array( [ -7 ] );
	const BERR = new Float64Array( [ -7 ] );
	const rcond = new Float64Array( [ -7 ] );
	const equed = [ 'yes' ];
	let info;
	zpptrf( 'upper', 3, AFP, 1, 0 );
	info = zppsvx( 'factored', 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 6 ), 1, 0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( equed[ 0 ], 'yes', 'equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( reinterpret( X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( toArray( reinterpret( B, 0 ) ), tc.b, 'b' );
	assert.deepStrictEqual( toArray( reinterpret( AFP, 0 ) ), tc.afp, 'afp' );
	assert.deepStrictEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( BERR ), tc.berr, 'berr' );
	assert.deepStrictEqual( toArray( S ), sv, 's' );
}

test( 'zppsvx: bad_scale_zero (a zero scale factor returns INFO = -8 and touches nothing; ticket 0165)', function t() {
	checkBadScale( [ 1.0, 0.0, 1.0 ], bad_scale_zero );
});

test( 'zppsvx: bad_scale_neg (a negative scale factor returns INFO = -8 and touches nothing; ticket 0165)', function t() {
	checkBadScale( [ 1.0, 2.0, -0.5 ], bad_scale_neg );
});

test( 'zppsvx: nrhs_zero (still factors A and computes RCOND; ticket 0039)', function t() {
	const tc = nrhs_zero;
	const r = runCase( 'not-factored', 'upper', 3, 0, AP_UPPER, [] );
	assert.strictEqual( r.info, tc.info, 'info' );
	assert.strictEqual( r.equed, 'none', 'equed' );
	assert.strictEqual( r.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( r.afp, tc.afp, 'afp' );
});

test( 'zppsvx: nrhs_zero_fact_e (equilibrates, factors and computes RCOND; ticket 0039)', function t() {
	const tc = nrhs_zero_fact_e;

	// A = [100 1+i 0.1; 1-i 1 0.05+0.05i; 0.1 0.05-0.05i 0.01], upper packed
	const AP = c128( [ 100, 0, 1, 1, 1, 0, 0.1, 0, 0.05, 0.05, 0.01, 0 ] );
	const AFP = new Complex128Array( 6 );
	const S = new Float64Array( 3 );
	const rcond = new Float64Array( [ -7 ] );
	const equed = [ 'none' ];
	const info = zppsvx( 'equilibrate', 'upper', 3, 0, AP, 1, 0, AFP, 1, 0, equed, S, 1, 0, new Complex128Array( 3 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Complex128Array( 6 ), 1, 0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( equed[ 0 ], 'yes', 'equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( S ), tc.s, 's' );
	assert.deepStrictEqual( toArray( reinterpret( AP, 0 ) ), tc.ap, 'ap' );
	assert.deepStrictEqual( toArray( reinterpret( AFP, 0 ) ), tc.afp, 'afp' );
});

test( 'zppsvx: n_zero_nrhs2 (N = 0 sets RCOND = 1 and FERR = BERR = 0; ticket 0039)', function t() {
	const tc = n_zero_nrhs2;
	const FERR = new Float64Array( [ -7, -7 ] );
	const BERR = new Float64Array( [ -7, -7 ] );
	const rcond = new Float64Array( [ -7 ] );
	const info = zppsvx( 'not-factored', 'upper', 0, 2, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, [ 'none' ], new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( BERR ), tc.berr, 'berr' );
});
