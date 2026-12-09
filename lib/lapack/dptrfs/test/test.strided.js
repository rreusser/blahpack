/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dptrfs from './../lib/strided.js';
import dpttrf from '../../dpttrf/lib/base.js';
import dpttrs from '../../dpttrs/lib/base.js';

// FIXTURES //

import basic_5x5 from './fixtures/basic_5x5.json' with { type: 'json' };
import multi_rhs_2 from './fixtures/multi_rhs_2.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import perturbed from './fixtures/perturbed.json' with { type: 'json' };
import safe1 from './fixtures/safe1.json' with { type: 'json' };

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

test( 'dptrfs: basic_5x5', function t() {

	const tc = basic_5x5;
	const d = new Float64Array( [ 4, 3, 2, 3, 4 ] );
	const e = new Float64Array( [ 2, -1.5, 0.5, -0.75 ] );
	const df = new Float64Array( d );
	const ef = new Float64Array( e );
	const b = new Float64Array( [ 8, 3.5, 5, 9.75, 17 ] );
	const x = new Float64Array( b );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Float64Array( 10 );
	dpttrf( 5, df, 1, 0, ef, 1, 0 );
	dpttrs( 5, 1, df, 1, 0, ef, 1, 0, x, 1, 5, 0 );
	const info = dptrfs( 5, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( ferr ), tc.ferr, 0.5, 'ferr' );
	assertArrayClose( toArray( berr ), tc.berr, 1e-14, 'berr' );
});

test( 'dptrfs: multi_rhs_2', function t() {

	const tc = multi_rhs_2;
	const d = new Float64Array( [ 4, 3, 2, 3, 4 ] );
	const e = new Float64Array( [ 2, -1.5, 0.5, -0.75 ] );
	const df = new Float64Array( d );
	const ef = new Float64Array( e );
	const b = new Float64Array( [ 8, 3.5, 5, 9.75, 17, 28, 17.5, 1, 6.75, 2.5 ] );
	const x = new Float64Array( b );
	const ferr = new Float64Array( 2 );
	const berr = new Float64Array( 2 );
	const work = new Float64Array( 10 );
	dpttrf( 5, df, 1, 0, ef, 1, 0 );
	dpttrs( 5, 2, df, 1, 0, ef, 1, 0, x, 1, 5, 0 );
	const info = dptrfs( 5, 2, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( ferr ), tc.ferr, 0.5, 'ferr' );
	assertArrayClose( toArray( berr ), tc.berr, 1e-10, 'berr' );
});

test( 'dptrfs: n_eq_1', function t() {

	const tc = n_eq_1;
	const d = new Float64Array( [ 5 ] );
	const e = new Float64Array( 0 );
	const df = new Float64Array( d );
	const ef = new Float64Array( 0 );
	const b = new Float64Array( [ 15 ] );
	const x = new Float64Array( b );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Float64Array( 2 );
	dpttrf( 1, df, 1, 0, ef, 1, 0 );
	dpttrs( 1, 1, df, 1, 0, ef, 1, 0, x, 1, 1, 0 );
	const info = dptrfs( 1, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( ferr ), tc.ferr, 0.5, 'ferr' );
	assertArrayClose( toArray( berr ), tc.berr, 1e-14, 'berr' );
});

test( 'dptrfs: n_eq_0', function t() {

	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );
	const df = new Float64Array( 0 );
	const ef = new Float64Array( 0 );
	const b = new Float64Array( 0 );
	const x = new Float64Array( 0 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Float64Array( 0 );
	const info = dptrfs( 0, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( ferr[ 0 ], 0.0, 'ferr zeroed' );
	assert.equal( berr[ 0 ], 0.0, 'berr zeroed' );
});

test( 'dptrfs: nrhs_eq_0', function t() {

	const d = new Float64Array( [ 4, 3, 2, 3, 4 ] );
	const e = new Float64Array( [ 2, -1.5, 0.5, -0.75 ] );
	const df = new Float64Array( d );
	const ef = new Float64Array( e );
	const b = new Float64Array( 5 );
	const x = new Float64Array( 5 );
	const ferr = new Float64Array( 0 );
	const berr = new Float64Array( 0 );
	const work = new Float64Array( 10 );
	const info = dptrfs( 5, 0, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dptrfs: perturbed', function t() {

	const tc = perturbed;
	const d = new Float64Array( [ 4, 3, 2, 3, 4 ] );
	const e = new Float64Array( [ 2, -1.5, 0.5, -0.75 ] );
	const df = new Float64Array( d );
	const ef = new Float64Array( e );
	const b = new Float64Array( [ 8, 3.5, 5, 9.75, 17 ] );
	const x = new Float64Array( b );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Float64Array( 10 );
	dpttrf( 5, df, 1, 0, ef, 1, 0 );
	dpttrs( 5, 1, df, 1, 0, ef, 1, 0, x, 1, 5, 0 );
	x[ 0 ] += 1e-10;
	x[ 2 ] -= 1e-10;
	x[ 4 ] += 1e-10;
	const info = dptrfs( 5, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assert.ok( berr[ 0 ] < 1e-14, 'berr is small' );
});

test( 'dptrfs: N = 0 with nrhs > 0 zeroes FERR and BERR, as the reference\'s quick return does (ticket 0077)', function t() {
	const FERR = new Float64Array( [ 9.0, 9.0 ] );
	const BERR = new Float64Array( [ 9.0, 9.0 ] );
	const z = new Float64Array( 1 );
	const info = dptrfs( 0, 2, z, 1, 0, z, 1, 0, z, 1, 0, z, 1, 0, z, 1, 1, 0, z, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( FERR ), [ 0.0, 0.0 ], 'FERR' );
	assert.deepEqual( Array.from( BERR ), [ 0.0, 0.0 ], 'BERR' );
});

test( 'dptrfs: row 3 decoupled with B(3) = 0 takes the SAFE1 branch of BERR (X, BERR and FERR match the reference)', function t() {
	const tc = safe1;
	const d = new Float64Array( [ 4, 3, 2, 3, 4 ] );
	const e = new Float64Array( [ 2, 0, 0, -0.75 ] );
	const b = new Float64Array( [ 8, 3.5, 0, 9.75, 17 ] );
	const x = new Float64Array( tc.x0 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Float64Array( 10 );
	const info = dptrfs( 5, 1, d, 1, 0, e, 1, 0, new Float64Array( tc.df ), 1, 0, new Float64Array( tc.ef ), 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assert.deepStrictEqual( toArray( berr ), tc.berr, 'berr' );
	assert.ok( Math.abs( ferr[ 0 ] - tc.ferr[ 0 ] ) <= 1e-12 * tc.ferr[ 0 ], 'ferr ' + ferr[ 0 ] + ' vs ' + tc.ferr[ 0 ] ); // eslint-disable-line max-len
});
