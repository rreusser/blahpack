/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgttrf from './../lib/strided.js';

// FIXTURES //

import basic_4 from './fixtures/basic_4.json' with { type: 'json' };
import pivot_4 from './fixtures/pivot_4.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import n2_nopivot from './fixtures/n2_nopivot.json' with { type: 'json' };
import n2_pivot from './fixtures/n2_pivot.json' with { type: 'json' };
import tiny_4 from './fixtures/tiny_4.json' with { type: 'json' };
import huge_4 from './fixtures/huge_4.json' with { type: 'json' };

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
* ToF64.
*
* @private
* @param {*} cArr - cArr
* @returns {*} result
*/
function toF64( cArr ) {
	return Array.prototype.slice.call( reinterpret( cArr, 0 ) );
}

// TESTS //

test( 'zgttrf: basic 4x4, no pivoting (diag dominant)', function t() {
	let i;

	const tc = basic_4;
	const DL = new Complex128Array( new Float64Array( [ 1.0, 0.0, 1.0, 0.5, 0.5, 0.0 ] ) ); // eslint-disable-line max-len
	const D = new Complex128Array( new Float64Array( [ 4.0, 1.0, 5.0, -1.0, 6.0, 0.0, 3.0, 2.0 ] ) ); // eslint-disable-line max-len
	const DU = new Complex128Array( new Float64Array( [ 2.0, 0.0, 1.0, -1.0, 0.5, 0.5 ] ) ); // eslint-disable-line max-len
	const DU2 = new Complex128Array( 2 );
	const IPIV = new Int32Array( 4 );
	const info = zgttrf( 4, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toF64( DL ), tc.DL, 1e-14, 'DL' );
	assertArrayClose( toF64( D ), tc.D, 1e-14, 'D' );
	assertArrayClose( toF64( DU ), tc.DU, 1e-14, 'DU' );
	assertArrayClose( toF64( DU2 ), tc.DU2, 1e-14, 'DU2' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgttrf: 4x4 with pivoting (small diag, large subdiag)', function t() {
	let i;

	const tc = pivot_4;
	const DL = new Complex128Array( new Float64Array( [ 10.0, 5.0, 8.0, 0.0, 7.0, -3.0 ] ) ); // eslint-disable-line max-len
	const D = new Complex128Array( new Float64Array( [ 0.1, 0.0, 0.2, 0.1, 0.3, 0.0, 0.4, -0.1 ] ) ); // eslint-disable-line max-len
	const DU = new Complex128Array( new Float64Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, -1.0 ] ) ); // eslint-disable-line max-len
	const DU2 = new Complex128Array( 2 );
	const IPIV = new Int32Array( 4 );
	const info = zgttrf( 4, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toF64( DL ), tc.DL, 1e-14, 'DL' );
	assertArrayClose( toF64( D ), tc.D, 1e-14, 'D' );
	assertArrayClose( toF64( DU ), tc.DU, 1e-14, 'DU' );
	assertArrayClose( toF64( DU2 ), tc.DU2, 1e-14, 'DU2' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgttrf: N=1', function t() {

	const tc = n1;
	const DL = new Complex128Array( 1 );
	const D = new Complex128Array( new Float64Array( [ 3.0, 2.0 ] ) );
	const DU = new Complex128Array( 1 );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const info = zgttrf( 1, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toF64( D ), tc.D, 1e-14, 'D' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
});

test( 'zgttrf: N=2, no pivot', function t() {
	let i;

	const tc = n2_nopivot;
	const DL = new Complex128Array( new Float64Array( [ 3.0, 1.0 ] ) );
	const D = new Complex128Array( new Float64Array( [ 5.0, -1.0, 4.0, 2.0 ] ) );
	const DU = new Complex128Array( new Float64Array( [ 2.0, 0.0 ] ) );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 2 );
	const info = zgttrf( 2, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toF64( DL ), tc.DL, 1e-14, 'DL' );
	assertArrayClose( toF64( D ), tc.D, 1e-14, 'D' );
	assertArrayClose( toF64( DU ), tc.DU, 1e-14, 'DU' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgttrf: N=2, with pivot', function t() {
	let i;

	const tc = n2_pivot;
	const DL = new Complex128Array( new Float64Array( [ 10.0, 5.0 ] ) );
	const D = new Complex128Array( new Float64Array( [ 0.1, 0.0, 3.0, 0.0 ] ) );
	const DU = new Complex128Array( new Float64Array( [ 1.0, 0.0 ] ) );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 2 );
	const info = zgttrf( 2, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( toF64( DL ), tc.DL, 1e-14, 'DL' );
	assertArrayClose( toF64( D ), tc.D, 1e-14, 'D' );
	assertArrayClose( toF64( DU ), tc.DU, 1e-14, 'DU' );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgttrf: N=0', function t() {

	const DL = new Complex128Array( 1 );
	const D = new Complex128Array( 1 );
	const DU = new Complex128Array( 1 );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const info = zgttrf( 0, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
});

test( 'zgttrf: singular matrix returns info > 0', function t() {

	const DL = new Complex128Array( new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] ) );
	const D = new Complex128Array( new Float64Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] ) ); // eslint-disable-line max-len
	const DU = new Complex128Array( new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] ) );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 3 );
	const info = zgttrf( 3, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.ok( info > 0, 'info > 0 for singular matrix' );
});

test( 'zgttrf: entries near 1e-160 (|D|^2 underflows) match the reference bit for bit', function t() {
	let i;

	const tc = tiny_4;
	const DL = new Complex128Array( new Float64Array( [ 10.0e-160, 5.0e-160, 1.0e-160, 0.5e-160, 7.0e-160, -3.0e-160 ] ) ); // eslint-disable-line max-len
	const D = new Complex128Array( new Float64Array( [ 0.1e-160, 0.0, 5.0e-160, -1.0e-160, 0.3e-160, 0.2e-160, 3.0e-160, 2.0e-160 ] ) ); // eslint-disable-line max-len
	const DU = new Complex128Array( new Float64Array( [ 1.0e-160, 1.0e-160, 2.0e-160, 0.0, 3.0e-160, -1.0e-160 ] ) ); // eslint-disable-line max-len
	const DU2 = new Complex128Array( 2 );
	const IPIV = new Int32Array( 4 );
	const info = zgttrf( 4, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( toF64( DL ), tc.DL, 'DL' );
	assert.deepStrictEqual( toF64( D ), tc.D, 'D' );
	assert.deepStrictEqual( toF64( DU ), tc.DU, 'DU' );
	assert.deepStrictEqual( toF64( DU2 ), tc.DU2, 'DU2' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgttrf: entries near 1e160 (|D|^2 overflows) match the reference bit for bit', function t() {
	let i;

	const tc = huge_4;
	const DL = new Complex128Array( new Float64Array( [ 10.0e160, 5.0e160, 1.0e160, 0.5e160, 7.0e160, -3.0e160 ] ) ); // eslint-disable-line max-len
	const D = new Complex128Array( new Float64Array( [ 0.1e160, 0.0, 5.0e160, -1.0e160, 0.3e160, 0.2e160, 3.0e160, 2.0e160 ] ) ); // eslint-disable-line max-len
	const DU = new Complex128Array( new Float64Array( [ 1.0e160, 1.0e160, 2.0e160, 0.0, 3.0e160, -1.0e160 ] ) ); // eslint-disable-line max-len
	const DU2 = new Complex128Array( 2 );
	const IPIV = new Int32Array( 4 );
	const info = zgttrf( 4, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( toF64( DL ), tc.DL, 'DL' );
	assert.deepStrictEqual( toF64( D ), tc.D, 'D' );
	assert.deepStrictEqual( toF64( DU ), tc.DU, 'DU' );
	assert.deepStrictEqual( toF64( DU2 ), tc.DU2, 'DU2' );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});
