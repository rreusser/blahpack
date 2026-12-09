/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhptrd from './../../zhptrd/lib/base.js';
import zupgtr from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import zupgtr_4x4_upper from './fixtures/zupgtr_4x4_upper.json' with { type: 'json' };
import zupgtr_4x4_lower from './fixtures/zupgtr_4x4_lower.json' with { type: 'json' };
import zupgtr_1x1 from './fixtures/zupgtr_1x1.json' with { type: 'json' };
import zupgtr_0x0 from './fixtures/zupgtr_0x0.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;

	assert.equal( actual.length, expected.length, msg + ' length' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: zhptrd's dznrm2 (in zlarfg) keeps its own summation order (ticket 0133), so
	// entries at rounding level (mathematically zero) differ from the reference
	// by rounding, which only the array's scale can judge.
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
* Converts a typed array slice to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @param {NonNegativeInteger} start - start index
* @param {NonNegativeInteger} end - end index
* @returns {Array} output array
*/
function toArray( arr, start, end ) {
	const out = [];
	let i;

	for ( i = start; i < end; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zupgtr: upper, 4x4', function t() {

	const tc = zupgtr_4x4_upper;

	// Upper packed Hermitian 4x4
	const AP = new Complex128Array( [
		4, 0,
		1, -1, 2, 0,
		-2, 1, 0, 0, 3, 0,
		2, 0, 1, -1, -2, -1, -1, 0
	] );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );

	zhptrd( 'upper', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );

	const Q = new Complex128Array( 16 );
	const WORK = new Complex128Array( 16 );
	const info = zupgtr( 'upper', 4, AP, 1, 0, TAU, 1, 0, Q, 1, 4, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	const qv = reinterpret( Q, 0 );
	assertArrayClose( toArray( qv, 0, 32 ), tc.Q, 1e-13, 'Q' );
});

test( 'zupgtr: lower, 4x4', function t() {

	const tc = zupgtr_4x4_lower;

	// Lower packed Hermitian 4x4
	const AP = new Complex128Array( [
		4, 0, 1, 1, -2, -1, 2, 0,
		2, 0, 0, 0, 1, -1,
		3, 0, -2, 1,
		-1, 0
	] );
	const d = new Float64Array( 4 );
	const e = new Float64Array( 3 );
	const TAU = new Complex128Array( 3 );

	zhptrd( 'lower', 4, AP, 1, 0, d, 1, 0, e, 1, 0, TAU, 1, 0 );

	const Q = new Complex128Array( 16 );
	const WORK = new Complex128Array( 16 );
	const info = zupgtr( 'lower', 4, AP, 1, 0, TAU, 1, 0, Q, 1, 4, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	const qv = reinterpret( Q, 0 );
	assertArrayClose( toArray( qv, 0, 32 ), tc.Q, 1e-13, 'Q' );
});

test( 'zupgtr: N=1', function t() {

	const tc = zupgtr_1x1;

	const AP = new Complex128Array( [ 5, 0 ] );
	const TAU = new Complex128Array( 0 );
	const Q = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );

	const info = zupgtr( 'upper', 1, AP, 1, 0, TAU, 1, 0, Q, 1, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
	const qv = reinterpret( Q, 0 );
	assertArrayClose( toArray( qv, 0, 2 ), tc.Q, 1e-13, 'Q' );
});

test( 'zupgtr: N=0', function t() {

	const tc = zupgtr_0x0;

	const AP = new Complex128Array( 0 );
	const TAU = new Complex128Array( 0 );
	const Q = new Complex128Array( 0 );
	const WORK = new Complex128Array( 0 );

	const info = zupgtr( 'upper', 0, AP, 1, 0, TAU, 1, 0, Q, 1, 1, 0, WORK, 1, 0 );

	assert.equal( info, tc.info );
});
