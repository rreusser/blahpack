/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetf2rk from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zhetf2_rk_signed_zeros_upper from './fixtures/zhetf2_rk_signed_zeros_upper.json' with { type: 'json' };
import zhetf2_rk_signed_zeros_lower from './fixtures/zhetf2_rk_signed_zeros_lower.json' with { type: 'json' };
import zhetf2_rk_signed_zeros_tiny_upper from './fixtures/zhetf2_rk_signed_zeros_tiny_upper.json' with { type: 'json' };
import zhetf2_rk_signed_zeros_tiny_lower from './fixtures/zhetf2_rk_signed_zeros_tiny_lower.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zhetf2_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Finds a test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	return null;
}

/**
* Asserts two scalars are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts two arrays are element-wise approximately equal.
*
* @private
* @param {ArrayLikeObject} actual - actual array
* @param {ArrayLikeObject} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts Fortran 1-based IPIV to 0-based JS IPIV.
*
* @private
* @param {ArrayLikeObject} fipiv - Fortran IPIV array
* @returns {Array} 0-based JS IPIV array
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} plain array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Runs a single factorization test case.
*
* @private
* @param {string} caseName - fixture case name
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - matrix order
* @param {Array} aInit - interleaved initial `A` (real/imag pairs)
*/
function runCase( caseName, uplo, N, aInit ) {
	const A = new Complex128Array( aInit );
	const e = new Complex128Array( N );
	const ipiv = new Int32Array( N );
	const tc = findCase( caseName );
	const info = zhetf2rk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.a, 1e-12, caseName + ': a' ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( e, 0 ) ), tc.e, 1e-12, caseName + ': e' ); // eslint-disable-line max-len
	assert.equal( info, tc.info, caseName + ': info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), caseName + ': ipiv' );
}


// TESTS //

test( 'zhetf2_rk: upper_4x4 Hermitian', function t() {
	// Column-major interleaved (4x4 = 32 float64s = 16 complex elements).
	// Upper triangle stored: col j has rows 0..j.
	const a = [
		4,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		2,
		5,
		0,
		0,
		0,
		0,
		0,
		3,
		-1,
		2,
		1,
		7,
		0,
		0,
		0,
		0.5,
		0.5,
		1,
		-2,
		3,
		0,
		6,
		0
	];
	runCase( 'upper_4x4', 'upper', 4, a );
});

test( 'zhetf2_rk: lower_4x4 Hermitian', function t() {
	const a = [
		4,
		0,
		1,
		-2,
		3,
		1,
		0.5,
		-0.5,
		0,
		0,
		5,
		0,
		2,
		-1,
		1,
		2,
		0,
		0,
		0,
		0,
		7,
		0,
		3,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		0
	];
	runCase( 'lower_4x4', 'lower', 4, a );
});

test( 'zhetf2_rk: indef_upper_4x4 (2x2 pivots)', function t() {
	const a = [
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		-1,
		4,
		2,
		0,
		0,
		0,
		0,
		3,
		0.5,
		5,
		-1,
		6,
		1.5,
		0,
		0
	];
	runCase( 'indef_upper_4x4', 'upper', 4, a );
});

test( 'zhetf2_rk: indef_lower_4x4 (2x2 pivots)', function t() {
	const a = [
		0,
		0,
		1,
		-1,
		2,
		1,
		3,
		-0.5,
		0,
		0,
		0,
		0,
		4,
		-2,
		5,
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		-1.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	];
	runCase( 'indef_lower_4x4', 'lower', 4, a );
});

test( 'zhetf2_rk: n1_lower', function t() {
	const a = [ 5, 0 ];
	runCase( 'n1_lower', 'lower', 1, a );
});

test( 'zhetf2_rk: n=0 quick return', function t() {
	const ipiv = new Int32Array( 0 );
	const A = new Complex128Array( 0 );
	const e = new Complex128Array( 0 );
	const info = zhetf2rk( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zhetf2_rk: singular_lower (info > 0)', function t() {
	const a = [
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		0
	];
	runCase( 'singular_lower', 'lower', 3, a );
});

test( 'zhetf2_rk: singular_upper (info > 0)', function t() {
	const a = [
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		0
	];
	runCase( 'singular_upper', 'upper', 3, a );
});

test( 'zhetf2_rk: indef_big_upper (tiny diagonal, large off-diagonal)', function t() {
	const a = [
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		1,
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		3,
		-1,
		4,
		1,
		0.1,
		0,
		0,
		0,
		0,
		0,
		5,
		2,
		6,
		-1,
		7,
		1.5,
		0.1,
		0,
		0,
		0,
		8,
		-0.5,
		9,
		0.5,
		10,
		-1.5,
		11,
		2,
		0.1,
		0
	];
	runCase( 'indef_big_upper', 'upper', 5, a );
});

test( 'zhetf2_rk: indef_big_lower (tiny diagonal, large off-diagonal)', function t() {
	const a = [
		0.1,
		0,
		2,
		-1,
		3,
		1,
		5,
		-2,
		8,
		0.5,
		0,
		0,
		0.1,
		0,
		4,
		-1,
		6,
		1,
		9,
		-0.5,
		0,
		0,
		0,
		0,
		0.1,
		0,
		7,
		-1.5,
		10,
		1.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0,
		11,
		-2,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.1,
		0
	];
	runCase( 'indef_big_lower', 'lower', 5, a );
});

test( 'zhetf2_rk: rook_upper_5x5 (rook cycle with p != k first swap)', function t() {
	const a = [
		0.03,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.06,
		0.01,
		3,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.05,
		-0.01,
		0.1,
		0.02,
		2,
		0,
		0,
		0,
		0,
		0,
		200,
		1,
		0.2,
		-0.1,
		0.4,
		0.2,
		0.02,
		0,
		0,
		0,
		100,
		-2,
		0.3,
		0.1,
		0.5,
		-0.2,
		100,
		1,
		0.01,
		0
	];
	runCase( 'rook_upper_5x5', 'upper', 5, a );
});

test( 'zhetf2_rk: rook_lower_5x5 (rook cycle with p != k first swap)', function t() {
	const a = [
		0.01,
		0,
		0.3,
		-0.1,
		0.5,
		0.2,
		100,
		-1,
		100,
		2,
		0,
		0,
		0.02,
		0,
		0.4,
		-0.2,
		0.2,
		0.1,
		200,
		-1,
		0,
		0,
		0,
		0,
		2,
		0,
		0.1,
		-0.02,
		0.05,
		0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		3,
		0,
		0.06,
		-0.01,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0.03,
		0
	];
	runCase( 'rook_lower_5x5', 'lower', 5, a );
});


// Scale equivariance (ticket 0142) //

/**
* Builds a 4-by-4 Hermitian matrix, scaled by `s`, whose factorization takes two 2-by-2 pivots; only the `uplo` triangle is set.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {number} s - scale factor
* @returns {Complex128Array} matrix
*/
function scaledIndefinite( uplo, s ) {
	// Upper-triangle entries [ i, j, re, im ] (i <= j); every value and its product with a power of two is exact:
	const entries = [
		[ 0, 0, 0, 0 ], [ 1, 1, 0.25, 0 ], [ 2, 2, 0, 0 ], [ 3, 3, 0.5, 0 ],
		[ 0, 1, 3, 2 ], [ 0, 2, 1, -1 ], [ 0, 3, 2, 0.5 ],
		[ 1, 2, 1, 1.5 ], [ 1, 3, -0.5, 2 ], [ 2, 3, 4, -3 ]
	];
	const A = new Complex128Array( 16 );
	const Av = reinterpret( A, 0 );
	let idx;
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		if ( uplo === 'upper' ) {
			idx = 2 * ( ( entries[ k ][ 1 ] * 4 ) + entries[ k ][ 0 ] );
			Av[ idx + 1 ] = entries[ k ][ 3 ] * s;
		} else {
			idx = 2 * ( ( entries[ k ][ 0 ] * 4 ) + entries[ k ][ 1 ] );
			Av[ idx + 1 ] = -entries[ k ][ 3 ] * s;
		}
		Av[ idx ] = entries[ k ][ 2 ] * s;
	}
	return A;
}

/**
* Marks the column-major positions of a factored 4-by-4 matrix that hold entries of the block-diagonal factor D (as opposed to multipliers).
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {Int32Array} IPIV - pivot indices (negative entries mark 2-by-2 blocks)
* @returns {Array<boolean>} mask
*/
function blockDiagonalMask( uplo, IPIV ) {
	const mask = [];
	let k;
	for ( k = 0; k < 16; k++ ) {
		mask.push( false );
	}
	if ( uplo === 'upper' ) {
		k = 3;
		while ( k >= 0 ) {
			mask[ ( k * 4 ) + k ] = true;
			if ( IPIV[ k ] < 0 ) {
				mask[ ( ( k - 1 ) * 4 ) + k - 1 ] = true;
				mask[ ( k * 4 ) + k - 1 ] = true;
				k -= 2;
			} else {
				k -= 1;
			}
		}
	} else {
		k = 0;
		while ( k < 4 ) {
			mask[ ( k * 4 ) + k ] = true;
			if ( IPIV[ k ] < 0 ) {
				mask[ ( ( k + 1 ) * 4 ) + k + 1 ] = true;
				mask[ ( k * 4 ) + k + 1 ] = true;
				k += 2;
			} else {
				k += 1;
			}
		}
	}
	return mask;
}

test( 'zhetf2_rk: a matrix scaled by 2^-600 and 2^600 factors to the unscaled factors times the scale, with the same pivots (ticket 0142)', function t() {
	// The 2-by-2 pivot update divides by D = DLAPY2( A(k-1,k) ). Computed as sqrt( re*re + im*im ), D was 0 at scale 2^-600 (squares underflow) and Infinity at 2^600 (squares overflow). With a scaled modulus, scaling A by a power of two scales D exactly, leaves the multipliers unchanged, and yields the same pivots. No product of two scaled entries is formed, so equality is exact.
	const uplos = [ 'upper', 'lower' ];
	const scales = [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ];
	let refIPIV;
	let refInfo;
	let IPIV;
	let info;
	let mask;
	let refA;
	let refE;
	let si;
	let ui;
	let Av;
	let Ev;
	let A;
	let e;
	let s;
	let i;
	for ( ui = 0; ui < uplos.length; ui++ ) {
		A = scaledIndefinite( uplos[ ui ], 1.0 );
		e = new Complex128Array( 4 );
		refIPIV = new Int32Array( 4 );
		refInfo = zhetf2rk( uplos[ ui ], 4, A, 1, 4, 0, e, 1, 0, refIPIV, 1, 0 );
		refA = reinterpret( A, 0 );
		refE = reinterpret( e, 0 );
		assert.strictEqual( refInfo, 0, uplos[ ui ] + ': info' );
		assert.ok( refIPIV[ 0 ] < 0 && refIPIV[ 3 ] < 0, uplos[ ui ] + ': two 2-by-2 pivots' );
		mask = blockDiagonalMask( uplos[ ui ], refIPIV );
		for ( si = 0; si < scales.length; si++ ) {
			s = scales[ si ];
			A = scaledIndefinite( uplos[ ui ], s );
			e = new Complex128Array( 4 );
			IPIV = new Int32Array( 4 );
			info = zhetf2rk( uplos[ ui ], 4, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0 );
			Av = reinterpret( A, 0 );
			Ev = reinterpret( e, 0 );
			assert.strictEqual( info, refInfo, uplos[ ui ] + ', s=' + s + ': info' );
			assert.deepStrictEqual( Array.from( IPIV ), Array.from( refIPIV ), uplos[ ui ] + ', s=' + s + ': IPIV' );
			for ( i = 0; i < 32; i++ ) {
				assert.strictEqual( Av[ i ], ( mask[ i >> 1 ] ) ? refA[ i ] * s : refA[ i ], uplos[ ui ] + ', s=' + s + ': A[' + i + ']' );
			}
			for ( i = 0; i < 8; i++ ) {
				assert.strictEqual( Ev[ i ], refE[ i ] * s, uplos[ ui ] + ', s=' + s + ': e[' + i + ']' );
			}
		}
	}
});

test( 'zhetf2_rk: 2x2 pivot (upper): D is DLAPY2 of the off-diagonal A(k-1,k), not its modulus; bit-exact against the reference (ticket 0150)', function t() {
	const tc = findCase( 'dlapy2_upper_3x3' );
	const n = 3;

	// D = DLAPY2( 1, -1.5 ) differs in the last bit from |1 - 1.5i|.
	const A = new Complex128Array( [
		// col 0
		9, 0,  0, 0,  0, 0,
		// col 1
		1, 0.5,  0.1, 0,  0, 0,
		// col 2
		0.5, -1,  1, -1.5,  0.2, 0
	] );
	const IPIV = new Int32Array( n );
	const e = new Complex128Array( n );
	let expected;
	let Av;
	let i;
	let Ev;

	const info = zhetf2rk( 'upper', n, A, 1, n, 0, e, 1, 0, IPIV, 1, 0 );

	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ), 'IPIV' );
	Av = reinterpret( A, 0 );
	expected = tc.a;
	for ( i = 0; i < 2 * n * n; i++ ) {
		assert.ok( Object.is( Av[ i ], expected[ i ] ), 'A[' + i + ']: expected ' + expected[ i ] + ', got ' + Av[ i ] );
	}
	Ev = reinterpret( e, 0 );
	for ( i = 0; i < 2 * n; i++ ) {
		assert.ok( Object.is( Ev[ i ], tc.e[ i ] ), 'e[' + i + ']: expected ' + tc.e[ i ] + ', got ' + Ev[ i ] );
	}
});

test( 'zhetf2_rk: 2x2 pivot (lower): D is DLAPY2 of the off-diagonal A(k+1,k), not its modulus; bit-exact against the reference (ticket 0150)', function t() {
	const tc = findCase( 'dlapy2_lower_3x3' );
	const n = 3;

	// D = DLAPY2( 1, -1.5 ) differs in the last bit from |1 - 1.5i|.
	const A = new Complex128Array( [
		// col 0
		0.1, 0,  1, -1.5,  1, 0.5,
		// col 1
		0, 0,  0.2, 0,  0.5, -1,
		// col 2
		0, 0,  0, 0,  9, 0
	] );
	const IPIV = new Int32Array( n );
	const e = new Complex128Array( n );
	let expected;
	let Av;
	let i;
	let Ev;

	const info = zhetf2rk( 'lower', n, A, 1, n, 0, e, 1, 0, IPIV, 1, 0 );

	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( IPIV ), convertIPIV( tc.ipiv ), 'IPIV' );
	Av = reinterpret( A, 0 );
	expected = tc.a;
	for ( i = 0; i < 2 * n * n; i++ ) {
		assert.ok( Object.is( Av[ i ], expected[ i ] ), 'A[' + i + ']: expected ' + expected[ i ] + ', got ' + Av[ i ] );
	}
	Ev = reinterpret( e, 0 );
	for ( i = 0; i < 2 * n; i++ ) {
		assert.ok( Object.is( Ev[ i ], tc.e[ i ] ), 'e[' + i + ']: expected ' + tc.e[ i ] + ', got ' + Ev[ i ] );
	}
});


// SIGNED ZEROS (ticket 0152) //

// Inputs of the signed-zero cases in test/fortran/test_zhetf2_rk.f90: the upper triangle by columns, as ( re, im ) pairs.
const SZ_UPPER = [ -0.3, 0.0, -3.0, -0.0, 2.0, 0.0, 1.5, 0.0, -0.5, -0.0, -0.05, 0.0, -2.0, 0.0, -1.0, -0.0, 4.0, -0.0, -0.1, 0.0 ];
const SZ_LOWER = [ -0.1, 0.0, 4.0, -0.0, -0.05, 0.0, -1.0, -0.0, -0.5, -0.0, 2.0, 0.0, -2.0, 0.0, 1.5, 0.0, -3.0, -0.0, -0.3, 0.0 ];
const SZ_TINY_UPPER = [ 1e-310, 0.0, -5e-311, -0.0, 2e-310, 0.0 ];
const SZ_TINY_LOWER = [ 1e-310, 0.0, -5e-311, 0.0, 2e-310, 0.0 ];

/**
* Returns the column-major Hermitian matrix whose upper triangle, by columns, is `upper`; the lower triangle is its conjugate.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array} upper - upper triangle as ( re, im ) pairs
* @returns {Float64Array} interleaved matrix
*/
function hermitian( N, upper ) {
	let out;
	let p;
	let i;
	let j;
	out = new Float64Array( 2 * N * N );
	p = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ 2 * ( i + ( j * N ) ) ] = upper[ p ];
			out[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = upper[ p + 1 ];
			if ( i < j ) {
				out[ 2 * ( j + ( i * N ) ) ] = upper[ p ];
				out[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -upper[ p + 1 ];
			}
			p += 2;
		}
	}
	return out;
}

test( 'zhetf2rk: matches the reference on signed zeros with 2-by-2 pivots (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	let e;
	A = new Complex128Array( hermitian( 4, SZ_UPPER ) );
	IPIV = new Int32Array( 4 );
	e = new Complex128Array( 4 );
	info = zhetf2rk( 'upper', 4, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_rk_signed_zeros_upper.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_rk_signed_zeros_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_rk_signed_zeros_upper.a, 'a' );
	assertReference( reinterpret( e, 0 ), zhetf2_rk_signed_zeros_upper.e, 'e' );
});

test( 'zhetf2rk: matches the reference on signed zeros with 2-by-2 pivots (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	let e;
	A = new Complex128Array( hermitian( 4, SZ_LOWER ) );
	IPIV = new Int32Array( 4 );
	e = new Complex128Array( 4 );
	info = zhetf2rk( 'lower', 4, A, 1, 4, 0, e, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_rk_signed_zeros_lower.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_rk_signed_zeros_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_rk_signed_zeros_lower.a, 'a' );
	assertReference( reinterpret( e, 0 ), zhetf2_rk_signed_zeros_lower.e, 'e' );
});

test( 'zhetf2rk: matches the reference with a diagonal pivot below the safe minimum (upper, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	let e;
	A = new Complex128Array( hermitian( 2, SZ_TINY_UPPER ) );
	IPIV = new Int32Array( 2 );
	e = new Complex128Array( 2 );
	info = zhetf2rk( 'upper', 2, A, 1, 2, 0, e, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_rk_signed_zeros_tiny_upper.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_rk_signed_zeros_tiny_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_rk_signed_zeros_tiny_upper.a, 'a' );
	assertReference( reinterpret( e, 0 ), zhetf2_rk_signed_zeros_tiny_upper.e, 'e' );
});

test( 'zhetf2rk: matches the reference with a diagonal pivot below the safe minimum (lower, signed zeros), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	let e;
	A = new Complex128Array( hermitian( 2, SZ_TINY_LOWER ) );
	IPIV = new Int32Array( 2 );
	e = new Complex128Array( 2 );
	info = zhetf2rk( 'lower', 2, A, 1, 2, 0, e, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhetf2_rk_signed_zeros_tiny_lower.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhetf2_rk_signed_zeros_tiny_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhetf2_rk_signed_zeros_tiny_lower.a, 'a' );
	assertReference( reinterpret( e, 0 ), zhetf2_rk_signed_zeros_tiny_lower.e, 'e' );
});
