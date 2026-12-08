/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zungtr from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';
import zhetrd from '../../zhetrd/lib/base.js';

// FIXTURES //

import zungtr_4x4_l from './fixtures/zungtr_4x4_l.json' with { type: 'json' };
import zungtr_4x4_u from './fixtures/zungtr_4x4_u.json' with { type: 'json' };
import zungtr_3x3_l from './fixtures/zungtr_3x3_l.json' with { type: 'json' };
import zungtr_1x1 from './fixtures/zungtr_1x1.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: zhetrd's dznrm2 (in zlarfg) keeps its own summation order (ticket 0133), so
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
* Extract a dense M-by-N complex matrix from a fixture's Q array which uses LDA stride.
* Fixture is interleaved re/im with LDA complex elements per column.
*
* @param {Array} Q - fixture data (2*LDA*N doubles)
* @param {number} M - rows to extract
* @param {number} N - columns to extract
* @param {number} LDA - leading dimension in the fixture
* @returns {Array} dense 2*M*N doubles
*/
function extractFixtureQ( Q, M, N, LDA ) {
	const out = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( Q[ 2 * (j * LDA + i) ] );
			out.push( Q[ 2 * (j * LDA + i) + 1 ] );
		}
	}
	return out;
}

/**
* Helper: performs zhetrd then zungtr and returns the Q matrix.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} AHerm - Hermitian matrix as interleaved re/im pairs (column-major, dense N*N complex)
* @returns {Object} { Q, Qv, d, e, info }
*/
function zhetrdThenZungtr( uplo, N, AHerm ) {
	let WORK = new Complex128Array( 256 );
	const TAU = new Complex128Array( Math.max( N - 1, 1 ) );
	const d = new Float64Array( N );
	const e = new Float64Array( Math.max( N - 1, 1 ) );
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	let i;

	// Copy input into A
	for ( i = 0; i < 2 * N * N; i++ ) {
		Av[ i ] = AHerm[ i ];
	}

	// Call zhetrd to reduce to tridiagonal form
	zhetrd( uplo, N, A, 1, N, 0, d, 1, 0, e, 1, 0, TAU, 1, 0, new Complex128Array( Math.max( 1, N * 32 ) ), 1, 0 );

	// Copy A to Q (A now contains reflectors)
	const Q = new Complex128Array( N * N );
	const Qv = reinterpret( Q, 0 );
	for ( i = 0; i < 2 * N * N; i++ ) {
		Qv[ i ] = Av[ i ];
	}

	// Allocate fresh WORK for zungtr
	WORK = new Complex128Array( 256 );

	// Call zungtr to generate Q
	const info = zungtr( uplo, N, Q, 1, N, 0, TAU, 1, 0, WORK, 1, 0 );

	return {
		Q: Q,
		Qv: reinterpret( Q, 0 ),
		d: d,
		e: e,
		TAU: TAU,
		info: info
	};
}

/**
* Build the 4x4 Hermitian matrix from the Fortran test.
* Full matrix (both triangles), column-major, interleaved re/im.
*/
function buildHerm4x4() {
	return new Float64Array([
		// col 0
		2, 0, 1, 1, 0.5, -0.5, 0, 0,
		// col 1
		1, -1, 3, 0, 0, 2, 1, -1,
		// col 2
		0.5, 0.5, 0, -2, 4, 0, 0.5, 0.5,
		// col 3
		0, 0, 1, 1, 0.5, -0.5, 5, 0
	]);
}

/**
* Build the 3x3 Hermitian matrix from the Fortran test.
*/
function buildHerm3x3() {
	return new Float64Array([
		// col 0
		4, 0, 1, -2, 0, 1,
		// col 1
		1, 2, 5, 0, 2, 0,
		// col 2
		0, -1, 2, 0, 6, 0
	]);
}

// TESTS //

test( 'zungtr: 4x4 lower', function t() {
	const tc = zungtr_4x4_l;
	const N = 4;
	const AHerm = buildHerm4x4();
	const result = zhetrdThenZungtr( 'lower', N, AHerm );
	// Fixture has LDA=N=4, so dense and fixture layout match
	const expected = extractFixtureQ( tc.Q, N, N, N );

	assert.equal( result.info, 0, 'info' );
	assertArrayClose( Array.from( result.Qv ), expected, 1e-13, 'Q' );
});

test( 'zungtr: 4x4 upper', function t() {
	const tc = zungtr_4x4_u;
	const N = 4;
	const AHerm = buildHerm4x4();
	const result = zhetrdThenZungtr( 'upper', N, AHerm );
	const expected = extractFixtureQ( tc.Q, N, N, N );

	assert.equal( result.info, 0, 'info' );
	assertArrayClose( Array.from( result.Qv ), expected, 1e-13, 'Q' );
});

test( 'zungtr: 3x3 lower', function t() {
	const tc = zungtr_3x3_l;
	const N = 3;
	const LDA_FIXTURE = 4; // Fortran test uses LDA=NMAX=4
	const AHerm = buildHerm3x3();
	const result = zhetrdThenZungtr( 'lower', N, AHerm );
	const expected = extractFixtureQ( tc.Q, N, N, LDA_FIXTURE );

	assert.equal( result.info, 0, 'info' );
	assertArrayClose( Array.from( result.Qv ), expected, 1e-13, 'Q' );
});

test( 'zungtr: 1x1', function t() {
	const tc = zungtr_1x1;
	const N = 1;
	const AHerm = new Float64Array([ 5, 0 ]);
	const result = zhetrdThenZungtr( 'lower', N, AHerm );

	assert.equal( result.info, 0, 'info' );
	assertArrayClose( Array.from( result.Qv ), tc.Q, 1e-14, 'Q' );
});

test( 'zungtr: N=0 quick return (lower)', function t() {
	const WORK = new Complex128Array( 4 );
	const TAU = new Complex128Array( 1 );
	const A = new Complex128Array( 1 );

	const info = zungtr( 'lower', 0, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zungtr: N=0 quick return (upper)', function t() {
	const WORK = new Complex128Array( 4 );
	const TAU = new Complex128Array( 1 );
	const A = new Complex128Array( 1 );

	const info = zungtr( 'upper', 0, A, 1, 1, 0, TAU, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zungtr: Q is unitary (4x4 lower)', function t() {
	const N = 4;
	const AHerm = buildHerm4x4();
	const result = zhetrdThenZungtr( 'lower', N, AHerm );
	const Qv = result.Qv;
	let reKI, imKI, reKJ, imKJ, sumRe, sumIm, i, j, k;

	// Verify Q^H * Q = I
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sumRe = 0.0;
			sumIm = 0.0;
			for ( k = 0; k < N; k++ ) {
				reKI = Qv[ 2 * (k + i * N) ];
				imKI = Qv[ 2 * (k + i * N) + 1 ];
				reKJ = Qv[ 2 * (k + j * N) ];
				imKJ = Qv[ 2 * (k + j * N) + 1 ];
				sumRe += reKI * reKJ + imKI * imKJ;
				sumIm += -imKI * reKJ + reKI * imKJ;
			}
			if ( i === j ) {
				assertClose( sumRe, 1.0, 1e-13, 'QHQ real[' + i + ',' + j + ']' );
			} else {
				assertClose( sumRe, 0.0, 1e-13, 'QHQ real[' + i + ',' + j + ']' );
			}
			assertClose( sumIm, 0.0, 1e-13, 'QHQ imag[' + i + ',' + j + ']' );
		}
	}
});

test( 'zungtr: Q is unitary (4x4 upper)', function t() {
	const N = 4;
	const AHerm = buildHerm4x4();
	const result = zhetrdThenZungtr( 'upper', N, AHerm );
	const Qv = result.Qv;
	let reKI, imKI, reKJ, imKJ, sumRe, sumIm, i, j, k;

	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sumRe = 0.0;
			sumIm = 0.0;
			for ( k = 0; k < N; k++ ) {
				reKI = Qv[ 2 * (k + i * N) ];
				imKI = Qv[ 2 * (k + i * N) + 1 ];
				reKJ = Qv[ 2 * (k + j * N) ];
				imKJ = Qv[ 2 * (k + j * N) + 1 ];
				sumRe += reKI * reKJ + imKI * imKJ;
				sumIm += -imKI * reKJ + reKI * imKJ;
			}
			if ( i === j ) {
				assertClose( sumRe, 1.0, 1e-13, 'QHQ real[' + i + ',' + j + ']' );
			} else {
				assertClose( sumRe, 0.0, 1e-13, 'QHQ real[' + i + ',' + j + ']' );
			}
			assertClose( sumIm, 0.0, 1e-13, 'QHQ imag[' + i + ',' + j + ']' );
		}
	}
});

test( 'zungtr: N=2 edge case (lower)', function t() {
	const N = 2;
	const AHerm = new Float64Array([ 3, 0, 1, 1, 1, -1, 5, 0 ]);
	const result = zhetrdThenZungtr( 'lower', N, AHerm );
	const Qv = result.Qv;
	let reKI, imKI, reKJ, imKJ, sumRe, sumIm, i, j, k;

	assert.equal( result.info, 0, 'info' );

	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sumRe = 0.0;
			sumIm = 0.0;
			for ( k = 0; k < N; k++ ) {
				reKI = Qv[ 2 * (k + i * N) ];
				imKI = Qv[ 2 * (k + i * N) + 1 ];
				reKJ = Qv[ 2 * (k + j * N) ];
				imKJ = Qv[ 2 * (k + j * N) + 1 ];
				sumRe += reKI * reKJ + imKI * imKJ;
				sumIm += -imKI * reKJ + reKI * imKJ;
			}
			if ( i === j ) {
				assertClose( sumRe, 1.0, 1e-14, 'QHQ real[' + i + ',' + j + ']' );
			} else {
				assertClose( sumRe, 0.0, 1e-14, 'QHQ real[' + i + ',' + j + ']' );
			}
			assertClose( sumIm, 0.0, 1e-14, 'QHQ imag[' + i + ',' + j + ']' );
		}
	}
});

test( 'zungtr: N=2 edge case (upper)', function t() {
	const N = 2;
	const AHerm = new Float64Array([ 3, 0, 1, 1, 1, -1, 5, 0 ]);
	const result = zhetrdThenZungtr( 'upper', N, AHerm );
	const Qv = result.Qv;
	let reKI, imKI, reKJ, imKJ, sumRe, sumIm, i, j, k;

	assert.equal( result.info, 0, 'info' );

	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sumRe = 0.0;
			sumIm = 0.0;
			for ( k = 0; k < N; k++ ) {
				reKI = Qv[ 2 * (k + i * N) ];
				imKI = Qv[ 2 * (k + i * N) + 1 ];
				reKJ = Qv[ 2 * (k + j * N) ];
				imKJ = Qv[ 2 * (k + j * N) + 1 ];
				sumRe += reKI * reKJ + imKI * imKJ;
				sumIm += -imKI * reKJ + reKI * imKJ;
			}
			if ( i === j ) {
				assertClose( sumRe, 1.0, 1e-14, 'QHQ real[' + i + ',' + j + ']' );
			} else {
				assertClose( sumRe, 0.0, 1e-14, 'QHQ real[' + i + ',' + j + ']' );
			}
			assertClose( sumIm, 0.0, 1e-14, 'QHQ imag[' + i + ',' + j + ']' );
		}
	}
});

test( 'zungtr: accepts the reference minimum max(1,N-1) past the blocking threshold and matches an optimal-WORK run (ticket 0100)', function t() {
	const N = 48;
	[ 'upper', 'lower' ].forEach( function each( uplo ) {
		const A = new Complex128Array( N * N );
		const Av = reinterpret( A, 0 );
		const TAU = new Complex128Array( N - 1 );
		let info;
		let i;
		let j;
		let p;
		let q;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i <= j; i++ ) {
				p = 2 * ( i + ( j * N ) );
				q = 2 * ( j + ( i * N ) );
				Av[ p ] = Math.sin( ( 0.31 * ( i + 1 ) * ( j + 2 ) ) + 0.2 );
				Av[ p + 1 ] = ( i === j ) ? 0.0 : Math.cos( ( 0.17 * ( i + 3 ) * ( j + 1 ) ) + 0.4 );
				Av[ q ] = Av[ p ];
				Av[ q + 1 ] = -Av[ p + 1 ];
			}
		}
		zhetrd( uplo, N, A, 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N - 1 ), 1, 0, TAU, 1, 0, new Complex128Array( N * 32 ), 1, 0 );
		const Q1 = new Complex128Array( Av );
		const Q2 = new Complex128Array( Av );
		info = zungtr( uplo, N, Q1, 1, N, 0, TAU, 1, 0, new Complex128Array( N - 1 ), 1, 0 );
		assert.equal( info, 0, uplo + ': info (minimum WORK)' );
		info = zungtr( uplo, N, Q2, 1, N, 0, TAU, 1, 0, new Complex128Array( ( N - 1 ) * 32 ), 1, 0 );
		assert.equal( info, 0, uplo + ': info (optimal WORK)' );
		const v1 = reinterpret( Q1, 0 );
		const v2 = reinterpret( Q2, 0 );
		for ( i = 0; i < v1.length; i++ ) {
			assert.ok( Math.abs( v1[ i ] - v2[ i ] ) < 1e-13, uplo + ': Q[' + i + ']' );
		}
		assert.throws( function throws() {
			zungtr( uplo, N, new Complex128Array( Av ), 1, N, 0, TAU, 1, 0, new Complex128Array( N - 2 ), 1, 0 );
		}, RangeError, uplo + ': one below the minimum' );
	});
});
