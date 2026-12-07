

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqhe from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_equil from './fixtures/upper_equil.json' with { type: 'json' };
import lower_equil from './fixtures/lower_equil.json' with { type: 'json' };
import no_equil from './fixtures/no_equil.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Creates the standard 3x3 Hermitian test matrix in column-major:
* A = [[4, 1+i, 0], [1-i, 9, 1], [0, 1, 16]]
*/
function makeA3() {
	return new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 9, 0, 1, 0, 0, 0, 1, 0, 16, 0 ] );
}

// TESTS //

test( 'zlaqhe: upper_equil', function t() {
	const tc = upper_equil;
	const A = makeA3();
	const s = new Float64Array( [ 0.5, 1.0/3.0, 0.25 ] );
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 3, A, 1, 3, 0, s, 1, 0, 0.05, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
});

test( 'zlaqhe: lower_equil', function t() {
	const tc = lower_equil;
	const A = makeA3();
	const s = new Float64Array( [ 0.5, 1.0/3.0, 0.25 ] );
	const equed = [ '' ];
	const out = zlaqhe( 'lower', 3, A, 1, 3, 0, s, 1, 0, 0.05, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
});

test( 'zlaqhe: no_equil', function t() {
	const tc = no_equil;
	const A = makeA3();
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 3, A, 1, 3, 0, new Float64Array( [ 1, 1, 1 ] ), 1, 0, 1.0, 16.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	// A should be unchanged
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
});

test( 'zlaqhe: n_zero', function t() {
	const A = new Complex128Array( 1 );
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 0, A, 1, 1, 0, new Float64Array( 1 ), 1, 0, 1.0, 1.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
});

test( 'zlaqhe: n_one', function t() {
	const tc = n_one;
	const A = new Complex128Array( [ 4, 0 ] );
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 1, A, 1, 1, 0, new Float64Array( [ 0.5 ] ), 1, 0, 0.01, 4.0, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'yes', 'equed' );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.a, 1e-14, 'a' );
});

test( 'zlaqhe: amax just above SMALL skips scaling (ticket 0089)', function t() {
	// Reference: SMALL = DLAMCH('Safe minimum') / DLAMCH('Precision'), LARGE = 1/SMALL.
	// SMALL = 2^-1022 / 2^-52 = 2^-970 <= amax = 1.5*2^-970 < 2^-969,
	// Where 2^-969 is the SMALL DLAMCH('E') would give. With scond 1.0 (>= THRESH),
	// The reference leaves A untouched and returns 'none'; DLAMCH('E') would scale ('yes').
	const amax = Math.pow( 2.0, -970 ) * 1.5;
	const A = new Complex128Array( [ 3.0, 2.0 ] );
	const s = new Float64Array( [ 2.0 ] );
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 1, A, 1, 1, 0, s, 1, 0, 1.0, amax, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	assert.deepEqual( Array.from( reinterpret( A, 0 ) ), [ 3.0, 2.0 ], 'A unchanged' );
});

test( 'zlaqhe: amax just below LARGE skips scaling (ticket 0089)', function t() {
	// Reference: SMALL = DLAMCH('Safe minimum') / DLAMCH('Precision'), LARGE = 1/SMALL.
	// LARGE = 1/SMALL = 2^970 >= amax = 1.5*2^969 > 2^969,
	// Where 2^969 is the LARGE DLAMCH('E') would give. With scond 1.0 (>= THRESH),
	// The reference leaves A untouched and returns 'none'; DLAMCH('E') would scale ('yes').
	const amax = Math.pow( 2.0, 969 ) * 1.5;
	const A = new Complex128Array( [ 3.0, 2.0 ] );
	const s = new Float64Array( [ 2.0 ] );
	const equed = [ '' ];
	const out = zlaqhe( 'upper', 1, A, 1, 1, 0, s, 1, 0, 1.0, amax, equed );
	assert.strictEqual( out, A, 'returns expected array' );
	assert.equal( equed[ 0 ], 'none', 'equed' );
	assert.deepEqual( Array.from( reinterpret( A, 0 ) ), [ 3.0, 2.0 ], 'A unchanged' );
});

test( 'zlaqhe: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// Entries cycle through ( 1, -0 ), ( -0, -0 ), ( -0, 1 ), ( -1, -0 ), ( 2, -3 ), ( -0, -2 ): gfortran scales each by the complex ( s, +0 ).
	const Z = [ 1, -0, -0, -0, -0, 1, -1, -0, 2, -3, -0, -2 ];
	const s = new Float64Array( [ 0.5, 4.0, 2.0 ] );
	const equed = [ '' ];
	let A;
	let k;

	A = new Complex128Array( 9 );
	for ( k = 0; k < 18; k++ ) {
		reinterpret( A, 0 )[ k ] = Z[ k % 12 ];
	}
	zlaqhe( 'upper', 3, A, 1, 3, 0, s, 1, 0, 0.01, 5.0, equed );
	assert.equal( equed[ 0 ], 'yes' );
	assertReference( reinterpret( A, 0 ), signed_zeros.a_upper, 'a_upper' );

	A = new Complex128Array( 9 );
	for ( k = 0; k < 18; k++ ) {
		reinterpret( A, 0 )[ k ] = Z[ k % 12 ];
	}
	zlaqhe( 'lower', 3, A, 1, 3, 0, s, 1, 0, 0.01, 5.0, equed );
	assert.equal( equed[ 0 ], 'yes' );
	assertReference( reinterpret( A, 0 ), signed_zeros.a_lower, 'a_lower' );
});
