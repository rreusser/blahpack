// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zlaesy from './../lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT, EXACT_ONLY } from '../../../../test/harness/exact.js';


// FIXTURES //

// Cases of test/fixtures/zlaesy.jsonl printed as hex bit patterns (test/fortran/test_zlaesy.f90): A, B, C, then RT1, RT2, EVSCAL, CS1, SN1, each as (re, im).
const BITS_CASES = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlaesy.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
}).filter( function hasBits( c ) {
	return c.bits !== void 0;
});


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}


/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Returns the IEEE 754 bit pattern of a double as 16 hex digits.
*
* @private
* @param {number} x - value
* @returns {string} hex digits
*/
function toHex( x ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setFloat64( 0, x );
	return v.getBigUint64( 0 ).toString( 16 ).toUpperCase().padStart( 16, '0' );
}

/**
* Runs zlaesy on the inputs of a bit-pattern fixture case and asserts every output part matches gfortran bit for bit.
*
* @private
* @param {string} name - fixture case name
*/
function checkBitsCase( name ) {
	const tc = BITS_CASES.find( function byName( c ) {
		return c.name === name;
	});
	const x = tc.bits.map( fromHex );
	const out = [ 'rt1', 'rt2', 'evscal', 'cs1', 'sn1' ].map( function alloc() {
		// The Fortran starts every output at (12345, 12345), so an output the routine leaves unassigned must keep it:
		return new Complex128Array( [ 12345.0, 12345.0 ] );
	});
	zlaesy.strided( new Complex128( x[ 0 ], x[ 1 ] ), new Complex128( x[ 2 ], x[ 3 ] ), new Complex128( x[ 4 ], x[ 5 ] ), out[ 0 ], 0, out[ 1 ], 0, out[ 2 ], 0, out[ 3 ], 0, out[ 4 ], 0 );
	const labels = [ 'rt1', 'rt2', 'evscal', 'cs1', 'sn1' ];
	for ( let k = 0; k < 5; k++ ) {
		const v = reinterpret( out[ k ], 0 );
		for ( let j = 0; j < 2; j++ ) {
			const expected = x[ 6 + ( 2 * k ) + j ];
			// Bit for bit in the reference-exact mode; by value (+0 equal to -0) in the componentwise default:
			assert.ok( ( EXACT ) ? Object.is( v[ j ], expected ) : ( v[ j ] === expected || ( Number.isNaN( v[ j ] ) && Number.isNaN( expected ) ) ), name + ': ' + labels[ k ] + ( ( j === 0 ) ? 'r' : 'i' ) + ': expected ' + tc.bits[ 6 + ( 2 * k ) + j ] + ', got ' + toHex( v[ j ] ) );
		}
	}
}


// TESTS //

test( 'zlaesy: main export is a function', function t() {
	assert.strictEqual( typeof zlaesy, 'function' );
});

test( 'zlaesy: attached to the main export is an `strided` method', function t() {
	assert.strictEqual( typeof zlaesy.strided, 'function' );
});

test( 'zlaesy: diagonal matrix (B=0), |A| >= |C|', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	evscalv[ 0 ] = 7.0;
	evscalv[ 1 ] = -7.0;
	// A = 2+1i, B = 0, C = 1-1i
	zlaesy.strided( new Complex128( 2.0, 1.0 ), new Complex128( 0.0, 0.0 ), new Complex128( 1.0, -1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// RT1 = A = 2+1i (larger magnitude)
	assertClose( rt1v[ 0 ], 2.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 1.0, 1e-14, 'rt1i' );

	// RT2 = C = 1-1i
	assertClose( rt2v[ 0 ], 1.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], -1.0, 1e-14, 'rt2i' );

	// CS1 = 1, SN1 = 0 (no swap needed)
	assertClose( cs1v[ 0 ], 1.0, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.0, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );

	// The reference does not assign EVSCAL when B = 0, so the caller's value stays
	assert.strictEqual( evscalv[ 0 ], 7.0, 'evscalr' );
	assert.strictEqual( evscalv[ 1 ], -7.0, 'evscali' );
});

test( 'zlaesy: diagonal matrix (B=0), |A| < |C| (swap)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 0.5+0i, B = 0, C = 3+2i
	zlaesy.strided( new Complex128( 0.5, 0.0 ), new Complex128( 0.0, 0.0 ), new Complex128( 3.0, 2.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// RT1 = C = 3+2i (larger magnitude, swapped)
	assertClose( rt1v[ 0 ], 3.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 2.0, 1e-14, 'rt1i' );

	// RT2 = A = 0.5
	assertClose( rt2v[ 0 ], 0.5, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	// CS1 = 0, SN1 = 1 (swapped)
	assertClose( cs1v[ 0 ], 0.0, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 1.0, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: real symmetric matrix', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 4, B = 1, C = 2
	// Eigenvalues: 3 +/- sqrt(2) = 4.414.., 1.586..
	zlaesy.strided( new Complex128( 4.0, 0.0 ), new Complex128( 1.0, 0.0 ), new Complex128( 2.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 4.41421356237309492, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 1.58578643762690485, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.923879532511286850, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.923879532511286850, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.382683432365089671, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: complex symmetric matrix', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 1+2i, B = 3+i, C = 2-i
	zlaesy.strided( new Complex128( 1.0, 2.0 ), new Complex128( 3.0, 1.0 ), new Complex128( 2.0, -1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 4.09807621135331601, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 1.36602540378443860, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], -1.09807621135331601, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], -0.366025403784438597, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.733944912506935387, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.196659946595164364, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.733944912506935387, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.196659946595164364, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.733944912506935387, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], -0.196659946595164337, 1e-14, 'sn1i' );
});

test( 'zlaesy: identity matrix', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 1, B = 0, C = 1
	zlaesy.strided( new Complex128( 1.0, 0.0 ), new Complex128( 0.0, 0.0 ), new Complex128( 1.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// Both eigenvalues = 1
	assertClose( rt1v[ 0 ], 1.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 1.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	// CS1 = 1, SN1 = 0 (no swap)
	assertClose( cs1v[ 0 ], 1.0, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.0, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: zero matrix', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 0, B = 0, C = 0
	zlaesy.strided( new Complex128( 0.0, 0.0 ), new Complex128( 0.0, 0.0 ), new Complex128( 0.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// Both eigenvalues = 0
	assertClose( rt1v[ 0 ], 0.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 0.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	// CS1 = 1, SN1 = 0
	assertClose( cs1v[ 0 ], 1.0, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.0, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: purely imaginary B', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 1, B = 2i, C = 3
	zlaesy.strided( new Complex128( 1.0, 0.0 ), new Complex128( 0.0, 2.0 ), new Complex128( 3.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 2.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 1.73205080756887719, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 2.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], -1.73205080756887719, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.733944912506935387, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.196659946595164364, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.733944912506935387, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.196659946595164364, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.733944912506935387, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], -0.196659946595164337, 1e-14, 'sn1i' );
});

test( 'zlaesy: equal diagonal elements with non-zero B', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 2+i, B = 1+i, C = 2+i (A === C)
	zlaesy.strided( new Complex128( 2.0, 1.0 ), new Complex128( 1.0, 1.0 ), new Complex128( 2.0, 1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 3.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 2.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 1.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.707106781186547462, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.707106781186547462, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.707106781186547462, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: large values (overflow-safe sqrt)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 1e100, B = 1e100, C = -1e100
	zlaesy.strided( new Complex128( 1e100, 0.0 ), new Complex128( 1e100, 0.0 ), new Complex128( -1e100, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 1.41421356237309522e100, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], -1.41421356237309522e100, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.923879532511286738, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.923879532511286738, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.382683432365089893, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: eigenvalue swap (|RT1| < |RT2| initially)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 0.1, B = 5, C = 0.2
	zlaesy.strided( new Complex128( 0.1, 0.0 ), new Complex128( 5.0, 0.0 ), new Complex128( 0.2, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 5.15024999375031278, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], -4.85024999375031207, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.703562541627431703, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.703562541627431703, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.710633344291378255, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: large SN1 (TABS > 1 branch)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 0, B = 0.01, C = 100
	zlaesy.strided( new Complex128( 0.0, 0.0 ), new Complex128( 0.01, 0.0 ), new Complex128( 100.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 100.00000099999999, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], -9.99999997475242708e-7, 1e-10, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 9.99999985000000379e-5, 1e-10, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 9.99999985000000379e-5, 1e-10, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.999999995000000141, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: eigenvalue swap in non-diagonal case', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = -10, B = 0.1, C = -8: |S+T| < |S-T| so eigenvalues swap
	zlaesy.strided( new Complex128( -10.0, 0.0 ), new Complex128( 0.1, 0.0 ), new Complex128( -8.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], -10.0049875621120883, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], -7.99501243788791083, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.998758526924799384, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.998758526924799384, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], -0.0498137018801523557, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], 0.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: csqrt with negative real part (re<0, im!=0)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = 1+4i, B = 1+i, C = 1; hits csqrt with negative real part
	zlaesy.strided( new Complex128( 1.0, 4.0 ), new Complex128( 1.0, 1.0 ), new Complex128( 1.0, 0.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	assertClose( rt1v[ 0 ], 1.48586827175664560, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 4.05817102727149237, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 0.514131728243354402, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], -0.0581710272714923704, 1e-14, 'rt2i' );

	assertClose( evscalv[ 0 ], 0.981470506015181710, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0553472813039068146, 1e-14, 'evscali' );
	assertClose( cs1v[ 0 ], 0.981470506015181710, 1e-14, 'cs1r' );
	assertClose( cs1v[ 1 ], 0.0553472813039068146, 1e-14, 'cs1i' );
	assertClose( sn1v[ 0 ], 0.278815202906358472, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], -0.194830567421225814, 1e-14, 'sn1i' );
});

test( 'zlaesy: evnorm < THRESH (eigenvectors not computed)', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const evscalv = reinterpret( evscal, 0 );
	const cs1 = new Complex128Array( 1 );
	const cs1v = reinterpret( cs1, 0 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	// A = i, B = 1, C = -i: eigenvalues are both 0
	// SN1 = -i, TABS = 1, sqrt(1 + (-i)^2) = sqrt(0) = 0
	// Evnorm = 0 < THRESH, so evscal = 0
	zlaesy.strided( new Complex128( 0.0, 1.0 ), new Complex128( 1.0, 0.0 ), new Complex128( 0.0, -1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// Both eigenvalues = 0
	assertClose( rt1v[ 0 ], 0.0, 1e-14, 'rt1r' );
	assertClose( rt1v[ 1 ], 0.0, 1e-14, 'rt1i' );
	assertClose( rt2v[ 0 ], 0.0, 1e-14, 'rt2r' );
	assertClose( rt2v[ 1 ], 0.0, 1e-14, 'rt2i' );

	// Eigenvectors not computed: EVSCAL = 0, SN1 keeps ( RT1 - A ) / B = -i, and CS1 is not assigned, as in the reference (fixture evscal_zero)
	assertClose( evscalv[ 0 ], 0.0, 1e-14, 'evscalr' );
	assertClose( evscalv[ 1 ], 0.0, 1e-14, 'evscali' );
	cs1v[ 0 ] = 7.0;
	cs1v[ 1 ] = -7.0;
	zlaesy.strided( new Complex128( 0.0, 1.0 ), new Complex128( 1.0, 0.0 ), new Complex128( 0.0, -1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );
	assert.equal( cs1v[ 0 ], 7.0, 'cs1r untouched' );
	assert.equal( cs1v[ 1 ], -7.0, 'cs1i untouched' );
	assertClose( sn1v[ 0 ], 0.0, 1e-14, 'sn1r' );
	assertClose( sn1v[ 1 ], -1.0, 1e-14, 'sn1i' );
});

test( 'zlaesy: mathematical property - trace and determinant preserved', function t() {
	const rt1 = new Complex128Array( 1 );
	const rt1v = reinterpret( rt1, 0 );
	const rt2 = new Complex128Array( 1 );
	const rt2v = reinterpret( rt2, 0 );
	const evscal = new Complex128Array( 1 );
	const cs1 = new Complex128Array( 1 );
	const sn1 = new Complex128Array( 1 );
	// For A = 1+2i, B = 3+i, C = 2-i
	zlaesy.strided( new Complex128( 1.0, 2.0 ), new Complex128( 3.0, 1.0 ), new Complex128( 2.0, -1.0 ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );

	// Verify RT1 + RT2 = A + C (trace preserved)
	const traceR = rt1v[ 0 ] + rt2v[ 0 ];
	const traceI = rt1v[ 1 ] + rt2v[ 1 ];
	assertClose( traceR, 3.0, 1e-14, 'trace real' );
	assertClose( traceI, 1.0, 1e-14, 'trace imag' );

	// Verify RT1 * RT2 = A*C - B*B (determinant preserved)

	// A*C = (1+2i)(2-i) = 2-i+4i-2i^2 = 4+3i

	// B*B = (3+i)^2 = 9+6i-1 = 8+6i

	// Det = AC - BB = (4+3i) - (8+6i) = -4-3i
	const detR = rt1v[ 0 ] * rt2v[ 0 ] - rt1v[ 1 ] * rt2v[ 1 ];
	const detI = rt1v[ 0 ] * rt2v[ 1 ] + rt1v[ 1 ] * rt2v[ 0 ];
	assertClose( detR, -4.0, 1e-13, 'det real' );
	assertClose( detI, -3.0, 1e-13, 'det imag' );
});

test( 'zlaesy: inputs scaled by 2^-600 and 2^600 scale the eigenvalues exactly, eigenvectors unchanged (ticket 0142)', function t() {
	const ref = run( 1.0 );
	let out;
	let s;

	assert.notStrictEqual( ref.evscal[ 0 ], 0.0, 'reference eigenvectors computed' );
	for ( s of [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ] ) {
		out = run( s );
		assert.strictEqual( out.rt1[ 0 ], ref.rt1[ 0 ] * s, 'rt1 real' );
		assert.strictEqual( out.rt1[ 1 ], ref.rt1[ 1 ] * s, 'rt1 imag' );
		assert.strictEqual( out.rt2[ 0 ], ref.rt2[ 0 ] * s, 'rt2 real' );
		assert.strictEqual( out.rt2[ 1 ], ref.rt2[ 1 ] * s, 'rt2 imag' );
		assert.deepStrictEqual( out.evscal, ref.evscal, 'evscal' );
		assert.deepStrictEqual( out.cs1, ref.cs1, 'cs1' );
		assert.deepStrictEqual( out.sn1, ref.sn1, 'sn1' );
	}

	/**
	* Runs zlaesy on `s*((A, B); (B, C))` with A = 1+2i, B = 3+i, C = 2-i.
	*
	* @private
	* @param {number} sc - exact power-of-two scale
	* @returns {Object} results
	*/
	function run( sc ) {
		const rt1 = new Complex128Array( 1 );
		const rt2 = new Complex128Array( 1 );
		const evscal = new Complex128Array( 1 );
		const cs1 = new Complex128Array( 1 );
		const sn1 = new Complex128Array( 1 );
		zlaesy.strided( new Complex128( sc, 2.0 * sc ), new Complex128( 3.0 * sc, sc ), new Complex128( 2.0 * sc, -sc ), rt1, 0, rt2, 0, evscal, 0, cs1, 0, sn1, 0 );
		return {
			'rt1': Array.from( reinterpret( rt1, 0 ) ),
			'rt2': Array.from( reinterpret( rt2, 0 ) ),
			'evscal': Array.from( reinterpret( evscal, 0 ) ),
			'cs1': Array.from( reinterpret( cs1, 0 ) ),
			'sn1': Array.from( reinterpret( sn1, 0 ) )
		};
	}
});

// The SQRT calls follow gfortran's COMPLEX*16 SQRT bit for bit, including the sign of a zero imaginary part (ticket 0149):

test( 'zlaesy: SQRT((T/Z)**2+(B/Z)**2) of (-0.75, -0) takes the negative imaginary root, as gfortran does (ticket 0149)', function t() {
	checkBitsCase( 'sqrt_disc_neg_zero_imag' );
});

test( 'zlaesy: SQRT((-1.25, -0)) takes the negative imaginary root, so RT1 = S-T = (-0, 1.618...) and RT2 = (+0, -0.618...), as gfortran does (ticket 0149)', function t() {
	checkBitsCase( 'sqrt_disc_signed_zero_rt' );
});

test( 'zlaesy: |SN1| > 1, the scaled SQRT of a general complex matches gfortran to the last bit (ticket 0149)', function t() {
	checkBitsCase( 'sqrt_sn1_large_rounding' );
});

test( 'zlaesy: |SN1| <= 1, SQRT(CONE+SN1*SN1) of a general complex matches gfortran to the last bit (ticket 0149)', function t() {
	checkBitsCase( 'sqrt_sn1_small_rounding' );
});

// Mixed real/complex arithmetic follows gfortran: a real operand is promoted to (x, +0) (ticket 0152):

// Componentwise, the signed zero reaches the SQRT and gives the conjugate eigenvalues: reference-exact mode only.
test( 'zlaesy: S = (A+C)*HALF and T = (A-C)*HALF are full multiplies by (0.5, +0), keeping gfortran\'s signed zeros (ticket 0152)', { 'skip': EXACT_ONLY }, function t() {
	checkBitsCase( 'half_multiply_signed_zero' );
});

test( 'zlaesy: T = Z*SQRT(...) is a full multiply by (Z, +0), keeping gfortran\'s signed zeros (ticket 0152)', function t() {
	checkBitsCase( 'z_multiply_signed_zero' );
});

test( 'zlaesy: (ONE/TABS)**2 + (SN1/TABS)**2 has imaginary part 0 + (-0) = +0, so SQRT takes gfortran\'s branch (ticket 0152)', function t() {
	checkBitsCase( 'real_plus_complex_signed_zero' );
});

test( 'zlaesy: EVNORM < THRESH sets only EVSCAL: SN1 keeps (RT1-A)/B and CS1 is left unassigned, as in the reference (ticket 0152)', function t() {
	checkBitsCase( 'evnorm_below_thresh_sn1' );
});
