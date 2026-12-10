// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlatrd from './../lib/strided.js';

// FIXTURES //

import upper_6x6_nb3 from './fixtures/upper_6x6_nb3.json' with { type: 'json' };
import lower_6x6_nb3 from './fixtures/lower_6x6_nb3.json' with { type: 'json' };
import lower_6x6_nb3_ldw7 from './fixtures/lower_6x6_nb3_ldw7.json' with { type: 'json' };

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
* Build the 6x6 Hermitian matrix from the Fortran test.
*/
function makeHerm6() {
	// Column-major interleaved: A(row, col), rows first within each column
	return new Complex128Array([
		// col 0
		10, 0,     1, -2,    0.5, 1,    0.3, -0.4,  0.1, 0.2,   0.2, -0.1,
		// col 1
		1, 2,      9, 0,     1.5, -1,   0.7, 0.3,   0.4, -0.5,  0.3, 0.2,
		// col 2
		0.5, -1,   1.5, 1,   8, 0,      2, -1.5,    0.6, 0.4,   0.5, -0.3,
		// col 3
		0.3, 0.4,  0.7, -0.3, 2, 1.5,   7, 0,       1, -0.8,    0.4, 0.6,
		// col 4
		0.1, -0.2, 0.4, 0.5, 0.6, -0.4, 1, 0.8,     6, 0,       1.5, -1,
		// col 5
		0.2, 0.1,  0.3, -0.2, 0.5, 0.3, 0.4, -0.6,  1.5, 1,     5, 0
	]);
}

// TESTS //

test( 'zlatrd: upper_6x6_nb3', function t() {
	const tc = upper_6x6_nb3;
	const A = makeHerm6();
	const e = new Float64Array( 5 );
	const TAU = new Complex128Array( 5 );
	const W = new Complex128Array( 6 * 3 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( TAU, 0 );
	const Wv = reinterpret( W, 0 );

	zlatrd( 'upper', 6, 3, A, 1, 6, 0, e, 1, 0, TAU, 1, 0, W, 1, 6, 0 );

	assertArrayClose( Array.from( Av ), tc.A, 1e-13, 'A' );
	assertArrayClose( Array.from( e ), tc.e, 1e-13, 'e' );
	assertArrayClose( Array.from( Tv ), tc.tau, 1e-13, 'tau' );
	assertArrayClose( Array.from( Wv ), tc.W, 1e-13, 'W' );
});

test( 'zlatrd: lower_6x6_nb3', function t() {
	const tc = lower_6x6_nb3;
	const A = makeHerm6();
	const e = new Float64Array( 5 );
	const TAU = new Complex128Array( 5 );
	const W = new Complex128Array( 6 * 3 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( TAU, 0 );
	const Wv = reinterpret( W, 0 );

	zlatrd( 'lower', 6, 3, A, 1, 6, 0, e, 1, 0, TAU, 1, 0, W, 1, 6, 0 );

	assertArrayClose( Array.from( Av ), tc.A, 1e-13, 'A' );
	assertArrayClose( Array.from( e ), tc.e, 1e-13, 'e' );
	assertArrayClose( Array.from( Tv ), tc.tau, 1e-13, 'tau' );
	assertArrayClose( Array.from( Wv ), tc.W, 1e-13, 'W' );
});

test( 'zlatrd: lower_6x6_nb3 with a padding row in W left unchanged', function t() {
	const tc = lower_6x6_nb3_ldw7;
	const A = makeHerm6();
	const e = new Float64Array( 5 );
	const TAU = new Complex128Array( 5 );
	const W = new Complex128Array( 7 * 3 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( TAU, 0 );
	const Wv = reinterpret( W, 0 );
	let j;

	// Row 6 (the padding row, LDW = 7) holds a value the routine must not touch:
	for ( j = 0; j < 3; j++ ) {
		W.set( [ 5.0, -3.0 ], ( j * 7 ) + 6 );
	}
	zlatrd( 'lower', 6, 3, A, 1, 6, 0, e, 1, 0, TAU, 1, 0, W, 1, 7, 0 );

	assertArrayClose( Array.from( Av ), tc.A, 1e-13, 'A' );
	assertArrayClose( Array.from( e ), tc.e, 1e-13, 'e' );
	assertArrayClose( Array.from( Tv ), tc.tau, 1e-13, 'tau' );
	assertArrayClose( Array.from( Wv ), tc.W, 1e-13, 'W' );
});

test( 'zlatrd: N=0 quick return', function t() {
	const A = new Complex128Array( 0 );
	const e = new Float64Array( 0 );
	const TAU = new Complex128Array( 0 );
	const W = new Complex128Array( 0 );
	// Should not throw
	zlatrd( 'upper', 0, 0, A, 1, 1, 0, e, 1, 0, TAU, 1, 0, W, 1, 1, 0 );
});
