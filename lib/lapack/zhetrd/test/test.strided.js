// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetrd from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_35x35 from './fixtures/upper_35x35.json' with { type: 'json' };
import lower_35x35 from './fixtures/lower_35x35.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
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
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* The 35x35 cases reduce through zlatrd, whose Householder norms come from dznrm2; in the default mode dznrm2 keeps
* its own summation order (ticket 0133), so entries at rounding level differ from the reference.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {number} tol - normwise tolerance (default mode), relative to the array's largest |expected|
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	let scale;
	let i;
	if ( EXACT ) {
		assertArrayEqual( actual, expected, msg );
		return;
	}
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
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
* Build 4x4 Hermitian matrix.
*/
function makeHerm4() {
	return new Complex128Array([
		4, 0,    1, -1,   2, 1,    0.5, -0.5,
		1, 1,    5, 0,    1, -2,   1, 1,
		2, -1,   1, 2,    6, 0,    2, -1,
		0.5, 0.5, 1, -1,  2, 1,   7, 0
	]);
}

/**
* Build 35x35 Hermitian matrix (same as Fortran test).
*/
function makeHerm35() {
	const data = [];
	let i, j, d;
	// Column-major: iterate cols then rows
	for ( j = 0; j < 35; j++ ) {
		for ( i = 0; i < 35; i++ ) {
			if ( i === j ) {
				data.push( 35 + i + 1 ); // dble(35 + i) with 1-based i
				data.push( 0 );
			} else if ( i < j ) {
				d = j - i + 1;
				data.push( 1.0 / d );
				data.push( 0.5 / d ); // upper triangle: positive imag
			} else {
				d = i - j + 1;
				data.push( 1.0 / d );
				data.push( -0.5 / d ); // lower triangle: conjugate (negative imag)
			}
		}
	}
	return new Complex128Array( data );
}

// TESTS //

test( 'zhetrd: upper_4x4 (unblocked path)', function t() {
	const tc = upper_4x4;
	const A = makeHerm4();
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );
	const info = zhetrd('upper', 4, A, 1, 4, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 4 * 32 ) ), 1, 0 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( TAU, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( Array.from( Av ), tc.A, 'A' );
	assertArrayEqual( Array.from( d ), tc.d, 'd' );
	assertArrayEqual( Array.from( e ), tc.e, 'e' );
	assertArrayEqual( Array.from( Tv ), tc.tau, 'tau' );
});

test( 'zhetrd: lower_4x4 (unblocked path)', function t() {
	const tc = lower_4x4;
	const A = makeHerm4();
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );
	const info = zhetrd('lower', 4, A, 1, 4, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 4 * 32 ) ), 1, 0 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( TAU, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( Array.from( Av ), tc.A, 'A' );
	assertArrayEqual( Array.from( d ), tc.d, 'd' );
	assertArrayEqual( Array.from( e ), tc.e, 'e' );
	assertArrayEqual( Array.from( Tv ), tc.tau, 'tau' );
});

test( 'zhetrd: N=1', function t() {
	const tc = n_one;
	const A = new Complex128Array( [ 3, 0 ] );
	const d = new Float64Array( 1 );
	const e = new Float64Array( 0 );
	const TAU = new Complex128Array( 0 );
	const info = zhetrd('upper', 1, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 1 * 32 ) ), 1, 0 );
	assert.equal( info, tc.info );
	assertClose( d[ 0 ], tc.d1, 1e-14, 'd1' );
});

test( 'zhetrd: N=0', function t() {
	const A = new Complex128Array( 0 );
	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );
	const TAU = new Complex128Array( 0 );
	const info = zhetrd('upper', 0, A, 1, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 0 * 32 ) ), 1, 0 );
	assert.equal( info, 0 );
});

test( 'zhetrd: upper_35x35 (blocked path)', function t() {
	const tc = upper_35x35;
	const A = makeHerm35();
	const d = new Float64Array( 35 );
	const e = new Float64Array( 34 );
	const TAU = new Complex128Array( 34 );
	const info = zhetrd('upper', 35, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 35 * 32 ) ), 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-12, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-12, 'e' );
	assertFixture( Array.from( Av ), tc.A, 1e-12, 'A' );
});

test( 'zhetrd: lower_35x35 (blocked path)', function t() {
	const tc = lower_35x35;
	const A = makeHerm35();
	const d = new Float64Array( 35 );
	const e = new Float64Array( 34 );
	const TAU = new Complex128Array( 34 );
	const info = zhetrd('lower', 35, A, 1, 35, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, 35 * 32 ) ), 1, 0 );
	const Av = reinterpret( A, 0 );
	assert.equal( info, tc.info );
	assertFixture( Array.from( d ), tc.d, 1e-12, 'd' );
	assertFixture( Array.from( e ), tc.e, 1e-12, 'e' );
	assertFixture( Array.from( Av ), tc.A, 1e-12, 'A' );
});
