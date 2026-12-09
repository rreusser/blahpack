/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsptrf from '../../zsptrf/lib/base.js';
import zspsvx from './../lib/strided.js';

// FIXTURES //

import fact_n_upper from './fixtures/fact_n_upper.json' with { type: 'json' };
import fact_n_lower from './fixtures/fact_n_lower.json' with { type: 'json' };
import fact_f_upper from './fixtures/fact_f_upper.json' with { type: 'json' };
import fact_f_lower from './fixtures/fact_f_lower.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import n_one_lower from './fixtures/n_one_lower.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import multi_rhs_lower from './fixtures/multi_rhs_lower.json' with { type: 'json' };
import n_zero_outputs from './fixtures/n_zero_outputs.json' with { type: 'json' };

// FUNCTIONS //

/**
* Helper: call zspsvx with packed storage arrays.
*
* @private
* @param {string} fact - 'not-factored' or 'factored'
* @param {string} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} nrhs - right-hand sides
* @param {Complex128Array} AP - original packed matrix
* @param {Complex128Array} AFP - factored packed matrix (input if factored)
* @param {Int32Array} IPIV - pivot indices (input if factored)
* @param {Complex128Array} B - RHS matrix (col-major, N-by-nrhs)
* @returns {Object} result with info, x, rcond, ferr, berr, afp, ipiv
*/
function callZspsvx( fact, uplo, N, nrhs, AP, AFP, IPIV, B ) {
	const rcond = new Float64Array( 1 );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Complex128Array( Math.max( 1, 2 * N ) );
	const RWORK = new Float64Array( Math.max( 1, N ) );
	const X = new Complex128Array( N * nrhs );

	const info = zspsvx( fact, uplo, N, nrhs, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': X,
		'rcond': rcond[ 0 ],
		'ferr': FERR,
		'berr': BERR,
		'afp': AFP,
		'ipiv': IPIV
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

test( 'zspsvx: fact_n_upper', function t() {

	const tc = fact_n_upper;

	// Upper packed: A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3)
	const AP = new Complex128Array( [ 4, 1, 2, -1, 5, 0.5, 1, 2, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Complex128Array( [ 7, 2, 10, -1.5, 10, 2 ] );
	const res = callZspsvx( 'not-factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
	assert.deepStrictEqual( toArray( reinterpret( res.afp, 0 ) ), tc.afp, 'afp' );
});

test( 'zspsvx: fact_n_lower', function t() {

	const tc = fact_n_lower;

	// Lower packed: A(1,1), A(2,1), A(3,1), A(2,2), A(3,2), A(3,3)
	const AP = new Complex128Array( [ 4, 1, 2, -1, 1, 2, 5, 0.5, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Complex128Array( [ 7, 2, 10, -1.5, 10, 2 ] );
	const res = callZspsvx( 'not-factored', 'lower', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
	assert.deepStrictEqual( toArray( reinterpret( res.afp, 0 ) ), tc.afp, 'afp' );
});

test( 'zspsvx: fact_f_upper', function t() {

	const tc = fact_f_upper;
	const AP = new Complex128Array( [ 4, 1, 2, -1, 5, 0.5, 1, 2, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( [ 4, 1, 2, -1, 5, 0.5, 1, 2, 3, -1, 6, 1 ] );
	const IPIV = new Int32Array( 3 );
	const B = new Complex128Array( [ 7, 2, 10, -1.5, 10, 2 ] );
	zsptrf( 'upper', 3, AFP, 1, 0, IPIV, 1, 0 );
	const res = callZspsvx( 'factored', 'upper', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: fact_f_lower', function t() {

	const tc = fact_f_lower;
	const AP = new Complex128Array( [ 4, 1, 2, -1, 1, 2, 5, 0.5, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( [ 4, 1, 2, -1, 1, 2, 5, 0.5, 3, -1, 6, 1 ] );
	const IPIV = new Int32Array( 3 );
	const B = new Complex128Array( [ 7, 2, 10, -1.5, 10, 2 ] );
	zsptrf( 'lower', 3, AFP, 1, 0, IPIV, 1, 0 );
	const res = callZspsvx( 'factored', 'lower', 3, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: n_zero', function t() {

	const tc = n_zero;
	const AP = new Complex128Array( 1 );
	const AFP = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Complex128Array( 1 );
	const res = callZspsvx( 'not-factored', 'upper', 0, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
});

test( 'zspsvx: n_one_upper', function t() {

	const tc = n_one_upper;
	const AP = new Complex128Array( [ 4, 1 ] );
	const AFP = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Complex128Array( [ 8, 2 ] );
	const res = callZspsvx( 'not-factored', 'upper', 1, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: n_one_lower', function t() {

	const tc = n_one_lower;
	const AP = new Complex128Array( [ 5, 2 ] );
	const AFP = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Complex128Array( [ 15, 6 ] );
	const res = callZspsvx( 'not-factored', 'lower', 1, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: singular', function t() {

	const tc = singular;
	const AP = new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] );
	const AFP = new Complex128Array( 3 );
	const IPIV = new Int32Array( 2 );
	const B = new Complex128Array( [ 1, 0, 2, 0 ] );
	const res = callZspsvx( 'not-factored', 'upper', 2, 1, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	assert.equal( res.rcond, tc.rcond, 'rcond' );
});

test( 'zspsvx: multi_rhs', function t() {

	const tc = multi_rhs;
	const AP = new Complex128Array( [ 4, 1, 2, -1, 5, 0.5, 1, 2, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( 6 );
	const IPIV = new Int32Array( 3 );

	// b(:,1) = A*[1;1;1], b(:,2) = A*[2+i; 3-i; 4]
	const B = new Complex128Array( [
		7, 2, 10, -1.5, 10, 2,
		16, 9, 32.5, -7.5, 32, 3
	] );
	const res = callZspsvx( 'not-factored', 'upper', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: multi_rhs_lower', function t() {

	const tc = multi_rhs_lower;
	const AP = new Complex128Array( [ 4, 1, 2, -1, 1, 2, 5, 0.5, 3, -1, 6, 1 ] );
	const AFP = new Complex128Array( 6 );
	const IPIV = new Int32Array( 3 );

	// Same RHS as multi_rhs test
	const B = new Complex128Array( [
		7, 2, 10, -1.5, 10, 2,
		16, 9, 32.5, -7.5, 32, 3
	] );
	const res = callZspsvx( 'not-factored', 'lower', 3, 2, AP, AFP, IPIV, B );
	assert.equal( res.info, tc.info, 'info' );
	const Xv = reinterpret( res.x, 0 );
	assert.deepStrictEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( res.rcond, tc.rcond, 'rcond' );
	assert.deepStrictEqual( toArray( res.ferr ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( toArray( res.berr ), tc.berr, 'berr' );
});

test( 'zspsvx: n_zero_outputs (N = 0 still sets rcond = 1 and FERR = BERR = 0, as the reference does)', function t() {
	const tc = n_zero_outputs;
	const AP = new Complex128Array( 1 );
	const AFP = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Complex128Array( 2 );
	const X = new Complex128Array( 2 );
	const WORK = new Complex128Array( 4 );
	const RWORK = new Float64Array( 4 );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0, -7.0 ] );
	const BERR = new Float64Array( [ -7.0, -7.0 ] );

	const info = zspsvx( 'not-factored', 'upper', 0, 2, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});
