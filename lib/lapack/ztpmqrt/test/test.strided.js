/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztpmqrt from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'ztpmqrt.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = rawLines.map( parseLine );


// VARIABLES //

// The Fortran test builds its inputs from expressions such as 0.1d0*dble(k) and from gfortran's COS and SIN (the
// platform libm), so the tests rebuild them the same way; libm differs from V8's Math.cos and Math.sin by one ulp at
// these integer arguments (1 to 40).
const LIBM_COS = {
	'6': 0.960170286650366,
	'20': 0.408082061813392
};
const LIBM_SIN = {
	'4': -0.7568024953079283,
	'21': 0.836655638536056,
	'24': -0.9055783620066239,
	'26': 0.7625584504796027
};


// FUNCTIONS //

/**
* Parses a JSON line into a fixture case.
*
* @private
* @param {string} line - JSON-encoded fixture case
* @returns {Object} parsed fixture case
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Locates a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Wraps an interleaved real-valued array into a Complex128Array view of the same buffer.
*
* @private
* @param {Array} interleaved - real and imaginary parts laid out as [re0, im0, re1, im1, ...]
* @returns {Complex128Array} Complex128Array backed by `interleaved`
*/
function complexFromInterleaved( interleaved ) {
	return new Complex128Array( ( new Float64Array( interleaved ) ).buffer );
}

/**
* Loads V/T fixtures from a `factors_*` case as Complex128Arrays.
*
* @private
* @param {string} name - case name
* @returns {Object} object with `V` and `T` Complex128Arrays
*/
function loadVT( name ) {
	const tc = findCase( name );
	return {
		'V': complexFromInterleaved( tc.V ),
		'T': complexFromInterleaved( tc.T )
	};
}


// TESTS //

test( 'ztpmqrt: SIDE=left, TRANS=no-transpose (Case A)', function t() {
	const WORK = new Complex128Array( 32 );
	const inputs = buildLeftA();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_A' );
	const info = ztpmqrt( 'left', 'no-transpose', 4, 3, 3, 2, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 4, 0, WORK, 1, 0 );
	const tc = findCase( 'left_notrans_A' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=conjugate-transpose (Case A)', function t() {
	const WORK = new Complex128Array( 32 );
	const inputs = buildLeftA();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_A' );
	const info = ztpmqrt( 'left', 'conjugate-transpose', 4, 3, 3, 2, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 4, 0, WORK, 1, 0 );
	const tc = findCase( 'left_ctrans_A' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=right, TRANS=no-transpose (Case B)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildRightB();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_right_B' );
	const info = ztpmqrt( 'right', 'no-transpose', 3, 4, 4, 2, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'right_notrans_B' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=right, TRANS=conjugate-transpose (Case B)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildRightB();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_right_B' );
	const info = ztpmqrt( 'right', 'conjugate-transpose', 3, 4, 4, 2, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'right_ctrans_B' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=no-transpose blocked (Case C)', function t() {
	const inputs = buildLeftC();
	const WORK = new Complex128Array( 256 );
	const vt = loadVT( 'factors_left_C' );
	const info = ztpmqrt( 'left', 'no-transpose', 8, 6, 6, 3, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, inputs.A, 1, 6, 0, inputs.B, 1, 8, 0, WORK, 1, 0 );
	const tc = findCase( 'left_notrans_C' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=conjugate-transpose blocked (Case C)', function t() {
	const inputs = buildLeftC();
	const WORK = new Complex128Array( 256 );
	const vt = loadVT( 'factors_left_C' );
	const info = ztpmqrt( 'left', 'conjugate-transpose', 8, 6, 6, 3, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, inputs.A, 1, 6, 0, inputs.B, 1, 8, 0, WORK, 1, 0 );
	const tc = findCase( 'left_ctrans_C' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=no-transpose, L=0 (Case D)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildLeftD();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_D' );
	const info = ztpmqrt( 'left', 'no-transpose', 5, 4, 3, 0, 2, vt.V, 1, 5, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 5, 0, WORK, 1, 0 );
	const tc = findCase( 'left_notrans_D' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=conjugate-transpose, L=0 (Case D)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildLeftD();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_D' );
	const info = ztpmqrt( 'left', 'conjugate-transpose', 5, 4, 3, 0, 2, vt.V, 1, 5, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 5, 0, WORK, 1, 0 );
	const tc = findCase( 'left_ctrans_D' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=right, TRANS=no-transpose, L=0 (Case D)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildRightD();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_D' );
	const info = ztpmqrt( 'right', 'no-transpose', 3, 4, 3, 0, 2, vt.V, 1, 5, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'right_notrans_D' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=right, TRANS=conjugate-transpose, L=0 (Case D)', function t() {
	const WORK = new Complex128Array( 64 );
	const inputs = buildRightD();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_D' );
	const info = ztpmqrt( 'right', 'conjugate-transpose', 3, 4, 3, 0, 2, vt.V, 1, 5, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'right_ctrans_D' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=no-transpose, L=K (Case E, fully triangular V)', function t() {
	const WORK = new Complex128Array( 32 );
	const inputs = buildLeftE();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_E' );
	const info = ztpmqrt( 'left', 'no-transpose', 3, 2, 3, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'left_notrans_E' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=conjugate-transpose, L=K (Case E)', function t() {
	const WORK = new Complex128Array( 32 );
	const inputs = buildLeftE();
	const A = inputs.A;
	const B = inputs.B;
	const vt = loadVT( 'factors_left_E' );
	const info = ztpmqrt( 'left', 'conjugate-transpose', 3, 2, 3, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, A, 1, 3, 0, B, 1, 3, 0, WORK, 1, 0 );
	const tc = findCase( 'left_ctrans_E' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=no-transpose, NB=K (Case F: single inner iteration)', function t() {
	const inputs = buildLeftF();
	const WORK = new Complex128Array( 64 );
	const vt = loadVT( 'factors_single' );
	const info = ztpmqrt( 'left', 'no-transpose', 5, 4, 4, 2, 4, vt.V, 1, 5, 0, vt.T, 1, 4, 0, inputs.A, 1, 4, 0, inputs.B, 1, 5, 0, WORK, 1, 0 );
	const tc = findCase( 'left_notrans_F' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: SIDE=left, TRANS=conjugate-transpose, NB=K (Case F)', function t() {
	const inputs = buildLeftF();
	const WORK = new Complex128Array( 64 );
	const vt = loadVT( 'factors_single' );
	const info = ztpmqrt( 'left', 'conjugate-transpose', 5, 4, 4, 2, 4, vt.V, 1, 5, 0, vt.T, 1, 4, 0, inputs.A, 1, 4, 0, inputs.B, 1, 5, 0, WORK, 1, 0 );
	const tc = findCase( 'left_ctrans_F' );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.A, 0 ) ), tc.A, 'A' );
	assert.deepStrictEqual( Array.from( reinterpret( inputs.B, 0 ) ), tc.B, 'B' );
});

test( 'ztpmqrt: quick return when M=0', function t() {
	const WORK = new Complex128Array( 4 );
	const V = new Complex128Array( 4 );
	const T = new Complex128Array( 4 );
	const A = new Complex128Array( 9 );
	const B = new Complex128Array( 4 );
	const Acopy = new Float64Array( reinterpret( A, 0 ) );
	const Bcopy = new Float64Array( reinterpret( B, 0 ) );

	// A is K-by-N with a valid leading dimension (reference: LDA >= max(1,K), else INFO = -13), so the call is one the layout wrapper also accepts (ticket 0074):
	const info = ztpmqrt( 'left', 'no-transpose', 0, 3, 3, 2, 2, V, 1, 1, 0, T, 1, 2, 0, A, 1, 3, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( reinterpret( A, 0 ), Acopy, 'A unchanged' );
	assert.deepStrictEqual( reinterpret( B, 0 ), Bcopy, 'B unchanged' );
});

test( 'ztpmqrt: quick return when N=0', function t() {
	const WORK = new Complex128Array( 4 );
	const V = new Complex128Array( 4 );
	const T = new Complex128Array( 4 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const Acopy = new Float64Array( reinterpret( A, 0 ) );
	const Bcopy = new Float64Array( reinterpret( B, 0 ) );
	const info = ztpmqrt( 'left', 'no-transpose', 4, 0, 3, 2, 2, V, 1, 1, 0, T, 1, 2, 0, A, 1, 1, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( reinterpret( A, 0 ), Acopy, 'A unchanged' );
	assert.deepStrictEqual( reinterpret( B, 0 ), Bcopy, 'B unchanged' );
});

test( 'ztpmqrt: quick return when K=0', function t() {
	const WORK = new Complex128Array( 4 );
	const V = new Complex128Array( 4 );
	const T = new Complex128Array( 4 );
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const Acopy = new Float64Array( reinterpret( A, 0 ) );
	const Bcopy = new Float64Array( reinterpret( B, 0 ) );
	const info = ztpmqrt( 'left', 'no-transpose', 4, 3, 0, 0, 1, V, 1, 1, 0, T, 1, 1, 0, A, 1, 1, 0, B, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepStrictEqual( reinterpret( A, 0 ), Acopy, 'A unchanged' );
	assert.deepStrictEqual( reinterpret( B, 0 ), Bcopy, 'B unchanged' );
});


// FUNCTIONS //

/**
* Builds a column-major complex matrix from a function of the 1-based indices, as the Fortran test fills it.
*
* @private
* @param {PositiveInteger} M - number of rows
* @param {PositiveInteger} N - number of columns
* @param {Function} fn - function (ii, jj) returning [re, im]
* @returns {Complex128Array} matrix
*/
function fill( M, N, fn ) {
	const out = new Float64Array( 2 * M * N );
	let ii, jj, k, z;
	for ( jj = 1; jj <= N; jj++ ) {
		for ( ii = 1; ii <= M; ii++ ) {
			z = fn( ii, jj );
			k = ( ( ( jj - 1 ) * M ) + ii - 1 ) * 2;
			out[ k ] = z[ 0 ];
			out[ k + 1 ] = z[ 1 ];
		}
	}
	return new Complex128Array( out.buffer );
}

/**
* Builds Case A inputs (init_AB_left: A is 3x3, B is 4x3).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildLeftA() {
	return {
		'A': fill( 3, 3, function a( ii, jj ) {
			const k = ( 3 * ( jj - 1 ) ) + ii;
			return [ k, 0.1 * k ];
		}),
		'B': fill( 4, 3, function b( ii, jj ) {
			return [ ( 0.5 * ii ) - jj, 0.2 * ( ii + jj ) ];
		})
	};
}

/**
* Builds Case B inputs (A and B are 3x4).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildRightB() {
	return {
		'A': fill( 3, 4, function a( ii, jj ) {
			return [ 1.0 + ii + ( 0.1 * jj ), 0.2 * ( ii + jj ) ];
		}),
		'B': fill( 3, 4, function b( ii, jj ) {
			return [ -1.0 + ( 0.5 * ii ) + jj, 0.3 * ( ii * jj ) ];
		})
	};
}

/**
* Builds Case D inputs for the left side (A is 3x4, B is 5x4).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildLeftD() {
	return {
		'A': fill( 3, 4, caseDA ),
		'B': fill( 5, 4, caseDB )
	};
}

/**
* Builds Case D inputs for the right side (A is 3x3, B is 3x4).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildRightD() {
	return {
		'A': fill( 3, 3, caseDA ),
		'B': fill( 3, 4, caseDB )
	};
}

/**
* Returns a Case D entry of A.
*
* @private
* @param {integer} ii - row (1-based)
* @param {integer} jj - column (1-based)
* @returns {Array<number>} [re, im]
*/
function caseDA( ii, jj ) {
	return [ ii + ( 0.5 * jj ), 0.1 * ( ii + jj ) ];
}

/**
* Returns a Case D entry of B.
*
* @private
* @param {integer} ii - row (1-based)
* @param {integer} jj - column (1-based)
* @returns {Array<number>} [re, im]
*/
function caseDB( ii, jj ) {
	return [ -ii + jj, 0.2 * ( ii * jj ) ];
}

/**
* Builds Case E inputs (A and B are 3x2).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildLeftE() {
	return {
		'A': fill( 3, 2, function a( ii, jj ) {
			return [ 1.0 + ii + ( 0.3 * jj ), 0.1 * ( ii + jj ) ];
		}),
		'B': fill( 3, 2, function b( ii, jj ) {
			return [ -2.0 + ( 0.5 * ii ) + jj, 0.2 * ( ii * jj ) ];
		})
	};
}

/**
* Builds Case C inputs (init_AB_left_LB: A is 6x6, B is 8x6).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildLeftC() {
	return {
		'A': fill( 6, 6, function a( ii, jj ) {
			return [ libmSin( ( ii * 2 ) + jj ), libmCos( ii + ( jj * 3 ) ) * 0.3 ];
		}),
		'B': fill( 8, 6, function b( ii, jj ) {
			return [ libmCos( ii + ( jj * 2 ) ) + 0.5, libmSin( ( ii * 3 ) + jj ) * 0.4 ];
		})
	};
}

/**
* Builds Case F inputs (A is 4x4, B is 5x4).
*
* @private
* @returns {Object} object with `A` and `B` Complex128Arrays
*/
function buildLeftF() {
	return {
		'A': fill( 4, 4, function a( ii, jj ) {
			return [ libmSin( ii + ( jj * 2 ) ), libmCos( ( ii * 3 ) + jj ) * 0.2 ];
		}),
		'B': fill( 5, 4, function b( ii, jj ) {
			return [ libmCos( ( ii * 2 ) + jj ) + 0.3, libmSin( ii + ( jj * 4 ) ) * 0.3 ];
		})
	};
}

/**
* Returns cos(k) as the Fortran test's libm computes it (V8's Math.cos differs by one ulp at some integers).
*
* @private
* @param {integer} k - argument
* @returns {number} cosine
*/
function libmCos( k ) {
	return ( LIBM_COS[ k ] === void 0 ) ? Math.cos( k ) : LIBM_COS[ k ];
}

/**
* Returns sin(k) as the Fortran test's libm computes it (V8's Math.sin differs by one ulp at some integers).
*
* @private
* @param {integer} k - argument
* @returns {number} sine
*/
function libmSin( k ) {
	return ( LIBM_SIN[ k ] === void 0 ) ? Math.sin( k ) : LIBM_SIN[ k ];
}
