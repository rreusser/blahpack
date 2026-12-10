/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgetc2 from './../../zgetc2/lib/base.js';
import zlatdf from './../lib/strided.js';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import realBattery from './fixtures/real_battery.json' with { type: 'json' };
import zlatdf_signed_zeros_1x1 from './fixtures/zlatdf_signed_zeros_1x1.json' with { type: 'json' };
import zlatdf_signed_zeros_2x2 from './fixtures/zlatdf_signed_zeros_2x2.json' with { type: 'json' };

// FIXTURES //

import ijob2_2x2 from './fixtures/ijob2_2x2.json' with { type: 'json' };
import ijob5_2x2 from './fixtures/ijob5_2x2.json' with { type: 'json' };
import ijob2_3x3 from './fixtures/ijob2_3x3.json' with { type: 'json' };
import ijob5_3x3 from './fixtures/ijob5_3x3.json' with { type: 'json' };
import ijob2_4x4 from './fixtures/ijob2_4x4.json' with { type: 'json' };
import ijob5_4x4 from './fixtures/ijob5_4x4.json' with { type: 'json' };
import complex_modulus_lookahead from './fixtures/complex_modulus_lookahead.json' with { type: 'json' };
import lookahead_row_interchange from './fixtures/lookahead_row_interchange.json' with { type: 'json' };
import tiny_diagonal from './fixtures/tiny_diagonal.json' with { type: 'json' };
import huge_diagonal from './fixtures/huge_diagonal.json' with { type: 'json' };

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
* @param {*} aOffset - aOffset
* @param {*} aStride - aStride
* @param {*} expected - expected value
* @param {*} n - n
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, aOffset, aStride, expected, n, tol, msg ) {
	let i;
	for ( i = 0; i < n; i++ ) {
		assertClose( actual[ aOffset + ( i * aStride ) ], expected[ i ], tol, msg + '[' + i + ']' ); // eslint-disable-line max-len
	}
}

/**
* Converts an interleaved real array to a Complex128Array.
*
* @private
* @param {Array} arr - interleaved array of re/im pairs
* @returns {Complex128Array} complex array
*/
function toComplex( arr ) {
	return new Complex128Array( arr );
}

// TESTS //

test( 'zlatdf is a function', function t() {
	assert.equal( typeof zlatdf, 'function' );
});

test( 'zlatdf: IJOB=2, 2x2 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob2_2x2;
	const Z = toComplex([
		4.0,
		1.0,
		2.0,
		0.5,
		3.0,
		-1.0,
		1.0,
		2.0
	]);
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	zgetc2( 2, Z, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, 0.5, -1.0, 1.0 ]);
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 2, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 4, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});

test( 'zlatdf: IJOB=5, 2x2 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob5_2x2;
	const Z = toComplex([
		4.0,
		1.0,
		2.0,
		0.5,
		3.0,
		-1.0,
		1.0,
		2.0
	]);
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	zgetc2( 2, Z, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, 0.5, -1.0, 1.0 ]);
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 4, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});

test( 'zlatdf: IJOB=2, 3x3 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob2_3x3;
	const Z = toComplex([
		5.0,
		1.0,
		7.0,
		0.0,
		6.0,
		-1.0,
		7.0,
		-2.0,
		10.0,
		1.0,
		8.0,
		0.5,
		6.0,
		0.5,
		8.0,
		-1.0,
		10.0,
		2.0
	]);
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	zgetc2( 3, Z, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, -0.5, -1.0, 1.0, 0.5, 0.0 ]);
	rdsum[ 0 ] = 1.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 2, 3, Z, 1, 3, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 6, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});

test( 'zlatdf: IJOB=5, 3x3 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob5_3x3;
	const Z = toComplex([
		5.0,
		1.0,
		7.0,
		0.0,
		6.0,
		-1.0,
		7.0,
		-2.0,
		10.0,
		1.0,
		8.0,
		0.5,
		6.0,
		0.5,
		8.0,
		-1.0,
		10.0,
		2.0
	]);
	const IPIV = new Int32Array( 3 );
	const JPIV = new Int32Array( 3 );
	zgetc2( 3, Z, 1, 3, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, -0.5, -1.0, 1.0, 0.5, 0.0 ]);
	rdsum[ 0 ] = 1.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 3, Z, 1, 3, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 6, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});

test( 'zlatdf: IJOB=2, 4x4 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob2_4x4;
	const Z = toComplex([
		5.0,
		1.0,
		7.0,
		0.0,
		6.0,
		-1.0,
		5.0,
		0.5,
		7.0,
		-2.0,
		10.0,
		1.0,
		8.0,
		0.5,
		7.0,
		-1.0,
		6.0,
		0.5,
		8.0,
		-1.0,
		10.0,
		2.0,
		9.0,
		1.0,
		5.0,
		-1.0,
		7.0,
		0.5,
		9.0,
		-0.5,
		10.0,
		3.0
	]);
	const IPIV = new Int32Array( 4 );
	const JPIV = new Int32Array( 4 );
	zgetc2( 4, Z, 1, 4, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, -0.5, -1.0, 1.0, 2.0, 0.0, -0.5, 0.5 ]);
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 2, 4, Z, 1, 4, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 8, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});

test( 'zlatdf: IJOB=5, tie-breaking branch with zero RHS', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const Z = toComplex([ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ]);
	const IPIV = new Int32Array( 2 );
	const JPIV = new Int32Array( 2 );
	zgetc2( 2, Z, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 0.0, 0.0, 0.0, 0.0 ]);
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assert.ok( Math.abs( rv[ 0 ] ) + Math.abs( rv[ 1 ] ) + Math.abs( rv[ 2 ] ) + Math.abs( rv[ 3 ] ) > 0, 'rhs should be non-zero after tie-breaking' ); // eslint-disable-line max-len
	assert.ok( rdsum[ 0 ] > 0.0, 'rdsum should be positive' );
});

test( 'zlatdf: IJOB=5, 4x4 system', function t() {
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );

	const tc = ijob5_4x4;
	const Z = toComplex([
		5.0,
		1.0,
		7.0,
		0.0,
		6.0,
		-1.0,
		5.0,
		0.5,
		7.0,
		-2.0,
		10.0,
		1.0,
		8.0,
		0.5,
		7.0,
		-1.0,
		6.0,
		0.5,
		8.0,
		-1.0,
		10.0,
		2.0,
		9.0,
		1.0,
		5.0,
		-1.0,
		7.0,
		0.5,
		9.0,
		-0.5,
		10.0,
		3.0
	]);
	const IPIV = new Int32Array( 4 );
	const JPIV = new Int32Array( 4 );
	zgetc2( 4, Z, 1, 4, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, -0.5, -1.0, 1.0, 2.0, 0.0, -0.5, 0.5 ]);
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 4, Z, 1, 4, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 8, 1e-12, 'rhs' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zlatdf: SPLUS and SMINU (sums of complex ABS) choose the reference\'s RHS bit for bit (complex ABS is hypot)', function t() {
	const tc = complex_modulus_lookahead;
	const rdsum = new Float64Array( [ 0.0 ] );
	const rdscal = new Float64Array( [ 1.0 ] );
	const Z = toComplex( [ 1.0, 0.0, 0.0, 0.0, 0.2, -0.6, 1.0, 0.0 ] );
	const IPIV = new Int32Array( [ 0, 1 ] );
	const JPIV = new Int32Array( [ 0, 1 ] );
	const RHS = toComplex( [ 0.5, 0.5, 0.0, 0.0 ] );
	zlatdf( 5, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( RHS, 0 ) ), tc.rhs, 'rhs' );
	assert.ok( Object.is( rdsum[ 0 ], tc.rdsum ), 'rdsum: expected ' + tc.rdsum + ', got ' + rdsum[ 0 ] );
	assert.ok( Object.is( rdscal[ 0 ], tc.rdscal ), 'rdscal: expected ' + tc.rdscal + ', got ' + rdscal[ 0 ] );
});

test( 'zlatdf: IJOB=5, U entries near 1e-160 and 1e160 (|Z(i,i)|^2 under/overflows) match the reference bit for bit', function t() {
	const cases = [ [ 1.0e-160, tiny_diagonal ], [ 1.0e160, huge_diagonal ] ];
	let rdscal;
	let rdsum;
	let IPIV;
	let JPIV;
	let RHS;
	let sc;
	let tc;
	let Z;
	let c;
	for ( c = 0; c < cases.length; c++ ) {
		sc = cases[ c ][ 0 ];
		tc = cases[ c ][ 1 ];
		rdsum = new Float64Array( [ 0.0 ] );
		rdscal = new Float64Array( [ 1.0 ] );
		Z = toComplex( [ sc * 1.0, sc * 0.5, 0.3, 0.1, sc * 0.2, sc * -0.6, sc * 0.7, sc * -0.4 ] ); // eslint-disable-line max-len
		IPIV = new Int32Array( [ 0, 1 ] );
		JPIV = new Int32Array( [ 0, 1 ] );
		RHS = toComplex( [ 0.5, 0.5, 0.25, -1.0 ] );
		zlatdf( 5, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
		assert.deepStrictEqual( Array.from( reinterpret( RHS, 0 ) ), tc.rhs, tc.name + ' rhs' );
		assert.ok( Object.is( rdsum[ 0 ], tc.rdsum ), tc.name + ' rdsum: expected ' + tc.rdsum + ', got ' + rdsum[ 0 ] ); // eslint-disable-line max-len
		assert.ok( Object.is( rdscal[ 0 ], tc.rdscal ), tc.name + ' rdscal: expected ' + tc.rdscal + ', got ' + rdscal[ 0 ] ); // eslint-disable-line max-len
	}
});

test( 'zlatdf: IJOB=2, Z near 1e200: every |XM(i)|^2 underflows and TEMP = CONE / 0 gives NaN, as in the reference', function t() {
	// Reference (test/fixtures/zlatdf.jsonl, case nullvector_underflow; NaN is not JSON, so it is written out here): RHS and RDSUM are NaN, RDSCAL stays 1
	const rdscal = new Float64Array( [ 1.0 ] );
	const rdsum = new Float64Array( [ 0.0 ] );
	const RHS = toComplex( [ 0.5, 0.5, 0.25, -1.0 ] );
	const Z = toComplex( [ 1.0e200, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0e200, 0.0 ] );
	let i;

	zlatdf( 2, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, new Int32Array( [ 0, 1 ] ), 1, 0, new Int32Array( [ 0, 1 ] ), 1, 0 );
	const rv = reinterpret( RHS, 0 );
	for ( i = 0; i < 4; i++ ) {
		assert.ok( Number.isNaN( rv[ i ] ), 'rhs[' + i + ']: expected NaN, got ' + rv[ i ] );
	}
	assert.ok( Number.isNaN( rdsum[ 0 ] ), 'rdsum: expected NaN, got ' + rdsum[ 0 ] );
	assert.ok( Object.is( rdscal[ 0 ], 1.0 ), 'rdscal: expected 1, got ' + rdscal[ 0 ] );
});

test( 'zlatdf: IJOB=5 applies a row interchange in IPIV before the last one', function t() {
	const tc = lookahead_row_interchange;
	const rdsum = new Float64Array( [ 0.0 ] );
	const rdscal = new Float64Array( [ 1.0 ] );
	const Z = toComplex( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] ); // eslint-disable-line max-len
	const IPIV = new Int32Array( [ 0, 2, 2 ] );
	const JPIV = new Int32Array( [ 0, 1, 2 ] );
	const RHS = toComplex( [ 0.5, 0.25, 2.0, -1.0, -3.0, 0.5 ] );
	zlatdf( 5, 3, Z, 1, 3, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( RHS, 0 ) ), tc.rhs, 'rhs' );
	assert.ok( Object.is( rdsum[ 0 ], tc.rdsum ), 'rdsum: expected ' + tc.rdsum + ', got ' + rdsum[ 0 ] );
	assert.ok( Object.is( rdscal[ 0 ], tc.rdscal ), 'rdscal: expected ' + tc.rdscal + ', got ' + rdscal[ 0 ] );
});

test( 'zlatdf: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// WORK(N) = RHS(N) + CONE and BP = RHS(J) + CONE: CONE is complex, so a -0 imaginary part of RHS becomes +0
	const rdsum = new Float64Array( [ 0.0 ] );
	const rdscal = new Float64Array( [ 1.0 ] );
	let Z = new Complex128Array( [ -1, 0 ] );
	let IPIV = new Int32Array( [ 0 ] );
	let JPIV = new Int32Array( [ 0 ] );
	let RHS = new Complex128Array( [ 0.5, -0 ] );
	zlatdf( 5, 1, Z, 1, 1, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	assertReference( reinterpret( RHS, 0 ), zlatdf_signed_zeros_1x1.rhs, 'rhs 1x1' );

	Z = new Complex128Array( [ 4, 1, 2, 0.5, 3, -1, 1, 2 ] );
	IPIV = new Int32Array( 2 );
	JPIV = new Int32Array( 2 );
	zgetc2( 2, Z, 1, 2, 0, IPIV, 1, 0, JPIV, 1, 0 );
	RHS = new Complex128Array( [ 1, -0, -1, -0 ] );
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 2, Z, 1, 2, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	assertReference( reinterpret( RHS, 0 ), zlatdf_signed_zeros_2x2.rhs, 'rhs 2x2' );
	assertReference( rdsum, zlatdf_signed_zeros_2x2.rdsum, 'rdsum' );
	assertReference( rdscal, zlatdf_signed_zeros_2x2.rdscal, 'rdscal' );
});

test( 'zlatdf: real battery (integer Z, zero imaginary parts of either sign), IJOB=2 (N=2) and IJOB=5 (N=2..4): bit for bit, zero signs included', function t() {
	let expected;
	let actual;
	let rdscal;
	let rdsum;
	let JPIV;
	let IPIV;
	let RHS;
	let tc;
	let Z;
	let i;
	let k;
	// The reference's -CONE is ( -1, -0 ); with ( -1, +0 ) the final RHS = RHS - XM of IJOB=2 flips the sign of zero imaginary parts:
	for ( k = 0; k < realBattery.length; k++ ) {
		tc = realBattery[ k ];
		Z = new Complex128Array( tc.z );
		RHS = new Complex128Array( tc.rhs_in );
		IPIV = new Int32Array( tc.ipiv.map( toZeroBased ) );
		JPIV = new Int32Array( tc.jpiv.map( toZeroBased ) );
		rdsum = new Float64Array( [ 0.0 ] );
		rdscal = new Float64Array( [ 1.0 ] );
		zlatdf( tc.ijob, tc.n, Z, 1, 4, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
		actual = Array.from( reinterpret( RHS, 0 ) ).concat( [ rdsum[ 0 ], rdscal[ 0 ] ] );
		expected = tc.rhs.concat( tc.rdsum, tc.rdscal ).map( fromHex );
		for ( i = 0; i < expected.length; i++ ) {
			assert.ok( Object.is( actual[ i ], expected[ i ] ), tc.name + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		}
	}

	/**
	* Converts a 1-based pivot index to 0-based.
	*
	* @private
	* @param {integer} v - 1-based index
	* @returns {integer} 0-based index
	*/
	function toZeroBased( v ) {
		return v - 1;
	}
});

test( 'zlatdf: IJOB=5, 4x4 system writes only RHS(1:N) (a trailing element of the buffer is unchanged)', function t() { // eslint-disable-line max-len
	const rdsum = new Float64Array( 1 );
	const rdscal = new Float64Array( 1 );
	const tc = ijob5_4x4;
	const Z = toComplex([
		5.0, 1.0, 7.0, 0.0, 6.0, -1.0, 5.0, 0.5,
		7.0, -2.0, 10.0, 1.0, 8.0, 0.5, 7.0, -1.0,
		6.0, 0.5, 8.0, -1.0, 10.0, 2.0, 9.0, 1.0,
		5.0, -1.0, 7.0, 0.5, 9.0, -0.5, 10.0, 3.0
	]);
	const IPIV = new Int32Array( 4 );
	const JPIV = new Int32Array( 4 );
	zgetc2( 4, Z, 1, 4, 0, IPIV, 1, 0, JPIV, 1, 0 );
	const RHS = toComplex([ 1.0, -0.5, -1.0, 1.0, 2.0, 0.0, -0.5, 0.5, 7.0, -3.0 ]); // eslint-disable-line max-len
	rdsum[ 0 ] = 0.0;
	rdscal[ 0 ] = 1.0;
	zlatdf( 5, 4, Z, 1, 4, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
	const rv = reinterpret( RHS, 0 );
	assertArrayClose( rv, 0, 1, tc.rhs, 8, 1e-12, 'rhs' );
	assert.strictEqual( rv[ 8 ], 7.0, 'trailing re unchanged' );
	assert.strictEqual( rv[ 9 ], -3.0, 'trailing im unchanged' );
	assertClose( rdsum[ 0 ], tc.rdsum, 1e-12, 'rdsum' );
	assertClose( rdscal[ 0 ], tc.rdscal, 1e-12, 'rdscal' );
});
