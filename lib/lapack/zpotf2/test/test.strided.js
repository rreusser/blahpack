

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpotf2 from './../lib/strided.js';
const strided = zpotf2;

// FIXTURES //

import upper_2x2 from './fixtures/upper_2x2.json' with { type: 'json' };
import lower_2x2 from './fixtures/lower_2x2.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import negcone_upper_3x3 from './fixtures/negcone_upper_3x3.json' with { type: 'json' };
import not_hpd from './fixtures/not_hpd.json' with { type: 'json' };
import not_hpd_lower from './fixtures/not_hpd_lower.json' with { type: 'json' };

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

// TESTS //

test( 'zpotf2: upper_2x2', function t() {
	const tc = upper_2x2;
	// A = [4 (2+i); . 5] HPD upper stored, column-major, LDA=2
	const A = new Complex128Array( [
		4, 0, 0, 0,
		2, 1, 5, 0
	] );
	const info = zpotf2( 'upper', 2, A, 1, 2, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zpotf2: lower_2x2', function t() {
	const tc = lower_2x2;
	// A = [4 .; (2-i) 5] HPD lower stored, column-major, LDA=2
	const A = new Complex128Array( [
		4, 0, 2, -1,
		0, 0, 5, 0
	] );
	const info = zpotf2( 'lower', 2, A, 1, 2, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zpotf2: n_zero (N=0 quick return)', function t() {
	const A = new Complex128Array( 1 );
	const info = zpotf2( 'upper', 0, A, 1, 1, 0 );
	assert.equal( info, 0 );
});

test( 'zpotf2: n_one (N=1)', function t() {
	const tc = n_one;
	const A = new Complex128Array( [ 9, 0 ] );
	const info = zpotf2( 'upper', 1, A, 1, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zpotf2: upper_3x3', function t() {
	const tc = upper_3x3;
	// A = [10 (2+i) (3-2i); . 8 (1+i); . . 6] upper stored, LDA=3
	const A = new Complex128Array( [
		10, 0, 0, 0, 0, 0,
		2, 1, 8, 0, 0, 0,
		3, -2, 1, 1, 6, 0
	] );
	const info = zpotf2( 'upper', 3, A, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zpotf2: lower_3x3', function t() {
	const tc = lower_3x3;
	// Same HPD matrix, lower stored
	const A = new Complex128Array( [
		10, 0, 2, -1, 3, 2,
		0, 0, 8, 0, 1, -1,
		0, 0, 0, 0, 6, 0
	] );
	const info = zpotf2( 'lower', 3, A, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zpotf2: not_hpd (upper, not positive definite)', function t() {
	const tc = not_hpd;
	const A = new Complex128Array( [
		1, 0, 0, 0,
		2, 1, 1, 0
	] );
	const info = zpotf2( 'upper', 2, A, 1, 2, 0 );
	assert.equal( info, tc.info );
});

test( 'zpotf2: not_hpd_lower (lower, not positive definite)', function t() {
	const tc = not_hpd_lower;
	const A = new Complex128Array( [
		1, 0, 2, -1,
		0, 0, 1, 0
	] );
	const info = zpotf2( 'lower', 2, A, 1, 2, 0 );
	assert.equal( info, tc.info );
});

// strided validation tests

test( 'zpotf2: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function() {
		strided( 'invalid', 3, new Complex128Array( 9 ), 1, 3, 0 );
	}, TypeError );
});

test( 'zpotf2: strided throws RangeError for negative N', function t() {
	assert.throws( function() {
		strided( 'upper', -1, new Complex128Array( 9 ), 1, 3, 0 );
	}, RangeError );
});


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zpotf2: ZGEMV gets the reference\'s -CONE = (-1, -0), so the zero update of a -0 entry gives +0 as in the reference (ticket 0147)', function t() {
	const tc = negcone_upper_3x3;
	const A = new Complex128Array( 9 );
	const av = reinterpret( A, 0 );
	av[ 0 ] = 1.0; // A(1,1)
	av[ 8 ] = 4.0; // A(2,2)
	av[ 12 ] = 0.5; // A(1,3)
	av[ 13 ] = 0.25;
	av[ 14 ] = -0.0; // A(2,3)
	av[ 15 ] = 0.5;
	av[ 16 ] = 9.0; // A(3,3)
	const info = zpotf2( 'upper', 3, A, 1, 3, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( av ), tc.A, 'A, signed zeros included' );
});
