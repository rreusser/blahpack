
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zlacn2 from './../lib/index.js';


// FIXTURES //

import identity_3x3 from './fixtures/identity_3x3.json' with { type: 'json' };
import complex_1x1 from './fixtures/complex_1x1.json' with { type: 'json' };
import complex_diag_4x4 from './fixtures/complex_diag_4x4.json' with { type: 'json' };
import dense_3x3 from './fixtures/dense_3x3.json' with { type: 'json' };
import upper_tri_5x5 from './fixtures/upper_tri_5x5.json' with { type: 'json' };

// HELPERS //

/**
* Run the zlacn2 reverse communication loop for a given complex matrix A.
*
* @private
* @param {number} N - matrix order
* @param {Float64Array} Av - matrix A stored column-major as interleaved re/im Float64
* @param {string} [mode] - 'strided' to use strided API, else uses base via strided passthrough
* @returns {Object} - { est, iterations }
*/
function runEstimate( N, Av, mode ) {
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	const EST = new Float64Array( 1 );
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const tmp = new Complex128Array( N );
	let iter = 0;
	const one = new Complex128( 1.0, 0.0 );
	const zero = new Complex128( 0.0, 0.0 );

	KASE[ 0 ] = 0;
	EST[ 0 ] = 0.0;

	while ( true ) {
		zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 1, 0 );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iter += 1;
		if ( iter > 20 ) {
			break;
		}
		if ( KASE[ 0 ] === 1 ) {
			// tmp = A * X
			zgemv( 'no-transpose', N, N, one, new Complex128Array( Av.buffer ), 1, N, 0, X, 1, 0, zero, tmp, 1, 0 );

			// Copy tmp -> X
			copyCV( tmp, X, N );
		} else {
			// tmp = A^H * X
			zgemv( 'conjugate-transpose', N, N, one, new Complex128Array( Av.buffer ), 1, N, 0, X, 1, 0, zero, tmp, 1, 0 );
			copyCV( tmp, X, N );
		}
	}
	return { 'est': EST[ 0 ], 'iterations': iter };
}

/**
* Copy complex array src to dst.
*/
function copyCV( src, dst, N ) {
	const sv = reinterpret( src, 0 );
	const dv = reinterpret( dst, 0 );
	let i;
	for ( i = 0; i < N * 2; i++ ) {
		dv[ i ] = sv[ i ];
	}
}

/**
* Build a column-major Float64Array for a complex matrix from a 2D array of [re, im] pairs.
* entries[i][j] = [re, im] for row i, col j.
*/
function buildMatrix( N, entries ) {
	const A = new Float64Array( N * N * 2 );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ ( j * N + i ) * 2 ] = entries[ i ][ j ][ 0 ];
			A[ ( j * N + i ) * 2 + 1 ] = entries[ i ][ j ][ 1 ];
		}
	}
	return A;
}

/**
* Asserts that two numbers are close within a relative tolerance.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that a reverse-communication run matches a Fortran fixture case.
*
* @private
* @param {Object} result - result of `runEstimate`
* @param {Object} tc - fixture case
*/
function assertFixture( result, tc ) {
	assertClose( result.est, tc.est, 1e-14, tc.name + ' est' );
	assert.strictEqual( result.iterations, tc.iterations, tc.name + ' iterations' );
}

// TESTS //

test( 'zlacn2: main export is a function', function t() {
	assert.strictEqual( typeof zlacn2, 'function' );
});

test( 'zlacn2: attached to the main export is an `strided` method', function t() {
	assert.strictEqual( typeof zlacn2.strided, 'function' );
});

test( 'zlacn2: identity_3x3', function t() {
	const entries = [
		[ [1, 0], [0, 0], [0, 0] ],
		[ [0, 0], [1, 0], [0, 0] ],
		[ [0, 0], [0, 0], [1, 0] ]
	];
	const A = buildMatrix( 3, entries );
	const result = runEstimate( 3, A );

	assertFixture( result, identity_3x3 );
});

test( 'zlacn2: complex_1x1', function t() {
	const A = new Float64Array( [ 3.0, 4.0 ] );
	const result = runEstimate( 1, A );

	assertFixture( result, complex_1x1 );
});

test( 'zlacn2: complex_diag_4x4', function t() {
	// Diag = [(1,2), (3,4), (0,1), (2,0)]
	// |diag| = [sqrt(5), 5, 1, 2] => max = 5
	const entries = [
		[ [1, 2], [0, 0], [0, 0], [0, 0] ],
		[ [0, 0], [3, 4], [0, 0], [0, 0] ],
		[ [0, 0], [0, 0], [0, 1], [0, 0] ],
		[ [0, 0], [0, 0], [0, 0], [2, 0] ]
	];
	const A = buildMatrix( 4, entries );
	const result = runEstimate( 4, A );

	assertFixture( result, complex_diag_4x4 );
});

test( 'zlacn2: dense_3x3', function t() {
	// A = [[1+i, 2-i, 0], [0, 3+2i, -1+i], [4-3i, 0, 2+i]]
	const entries = [
		[ [1, 1], [2, -1], [0, 0] ],
		[ [0, 0], [3, 2], [-1, 1] ],
		[ [4, -3], [0, 0], [2, 1] ]
	];
	const A = buildMatrix( 3, entries );
	const result = runEstimate( 3, A );

	assertFixture( result, dense_3x3 );
});

test( 'zlacn2: upper_tri_5x5', function t() {
	const entries = [
		[ [2, 1], [1, 0], [0, 1], [1, 1], [0, 0] ],
		[ [0, 0], [3, -1], [2, 0], [0, 0], [1, 2] ],
		[ [0, 0], [0, 0], [1, 1], [1, -1], [0, 0] ],
		[ [0, 0], [0, 0], [0, 0], [4, 0], [2, 1] ],
		[ [0, 0], [0, 0], [0, 0], [0, 0], [1, -2] ]
	];
	const A = buildMatrix( 5, entries );
	const result = runEstimate( 5, A );

	assertFixture( result, upper_tri_5x5 );
});

test( 'zlacn2: KASE=0 initializes X to 1/N and sets KASE=1', function t() {
	// Test the initial call directly
	const N = 3;
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	let i;

	KASE[ 0 ] = 0;
	zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 1, 0 );

	assert.strictEqual( KASE[ 0 ], 1, 'KASE should be 1 after init' );
	assert.strictEqual( ISAVE[ 0 ], 1, 'ISAVE[0] should be 1' );

	const xv = reinterpret( X, 0 );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( xv[ i * 2 ] - 1.0 / N ) < 1e-15, 'X[' + i + '] real should be 1/N' );
		assert.ok( Math.abs( xv[ i * 2 + 1 ] ) < 1e-15, 'X[' + i + '] imag should be 0' );
	}
});

test( 'zlacn2: N=1 returns immediately after first A*X multiplication', function t() {
	// For N=1, after KASE=0 init, user does A*X, then next call returns KASE=0
	const N = 1;
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );

	KASE[ 0 ] = 0;

	// First call: init
	zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 1 );

	// Simulate A*X where A = (3+4i), X = (1+0i)
	const xv = reinterpret( X, 0 );
	xv[ 0 ] = 3.0;
	xv[ 1 ] = 4.0;

	// Second call: should return KASE=0 with est = |3+4i| = 5
	zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 0, 'KASE should be 0 for N=1 after first multiply' );
	assert.ok( Math.abs( EST[ 0 ] - 5.0 ) < 1e-10, 'EST should be 5.0' );
});

test( 'zlacn2: estimate is a lower bound for the true 1-norm', function t() {
	// For any matrix, zlacn2 produces a lower bound on the 1-norm.
	// True 1-norm = max column sum of absolute values.
	// Test with a known matrix where we can compute the true 1-norm.
	const entries = [
		[ [1, 1], [2, -1], [0, 0] ],
		[ [0, 0], [3, 2], [-1, 1] ],
		[ [4, -3], [0, 0], [2, 1] ]
	];
	const A = buildMatrix( 3, entries );
	const result = runEstimate( 3, A );

	// Compute true 1-norm (max column sum of |a_ij|)
	const colSums = [ 0, 0, 0 ];
	let i, j, re, im;
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			re = entries[ i ][ j ][ 0 ];
			im = entries[ i ][ j ][ 1 ];
			colSums[ j ] += Math.sqrt( re * re + im * im );
		}
	}
	const trueNorm = Math.max.apply( null, colSums );

	// Estimate should be <= true norm (it's a lower bound in general, but often exact)
	assert.ok( result.est <= trueNorm + 1e-10, 'estimate should not exceed true 1-norm' );
	assert.ok( result.est > 0, 'estimate should be positive' );
});

test( 'zlacn2: works with stride and offset for ISAVE', function t() {
	// Use stride=2 and offset=1 for ISAVE to test non-trivial stride/offset
	const N = 3;
	const entries = [
		[ [1, 0], [0, 0], [0, 0] ],
		[ [0, 0], [1, 0], [0, 0] ],
		[ [0, 0], [0, 0], [1, 0] ]
	];
	const Av = buildMatrix( N, entries );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 7 ); // offset=1, stride=2 => indices 1,3,5
	const EST = new Float64Array( 1 );
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const tmp = new Complex128Array( N );
	const one = new Complex128( 1.0, 0.0 );
	const zero = new Complex128( 0.0, 0.0 );
	let iter = 0;
	const A = new Complex128Array( Av.buffer );

	KASE[ 0 ] = 0;

	while ( true ) {
		zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 2, 1 );
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		iter += 1;
		if ( iter > 20 ) {
			break;
		}
		if ( KASE[ 0 ] === 1 ) {
			zgemv( 'no-transpose', N, N, one, A, 1, N, 0, X, 1, 0, zero, tmp, 1, 0 );
			copyCV( tmp, X, N );
		} else {
			zgemv( 'conjugate-transpose', N, N, one, A, 1, N, 0, X, 1, 0, zero, tmp, 1, 0 );
			copyCV( tmp, X, N );
		}
	}
	assert.ok( Math.abs( EST[ 0 ] - 1.0 ) < 1e-10, 'est should be 1.0 for identity' );
});

test( 'zlacn2: works with non-unit stride for V and X', function t() {
	// Use stride=2 for V and X (only use every other element)
	const N = 1;
	const V = new Complex128Array( 3 ); // stride=2, only index 0 used for N=1
	const X = new Complex128Array( 3 );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );

	KASE[ 0 ] = 0;
	zlacn2.strided( N, V, 2, 0, X, 2, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 1 );

	// Set X[0] = 7+0i (simulating A*X where A=(7,0))
	const xv = reinterpret( X, 0 );
	xv[ 0 ] = 7.0;
	xv[ 1 ] = 0.0;

	zlacn2.strided( N, V, 2, 0, X, 2, 0, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 0 );
	assert.ok( Math.abs( EST[ 0 ] - 7.0 ) < 1e-10, 'est should be 7.0' );
});

test( 'zlacn2: works with offset for V and X', function t() {
	// Use offset=1 for both V and X
	const N = 1;
	const V = new Complex128Array( 3 );
	const X = new Complex128Array( 3 );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );

	KASE[ 0 ] = 0;
	zlacn2.strided( N, V, 1, 1, X, 1, 1, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 1 );

	// Check that X[1] (offset=1) was set to 1/N=1.0
	const xv = reinterpret( X, 0 );
	assert.ok( Math.abs( xv[ 2 ] - 1.0 ) < 1e-15, 'X at offset 1 real should be 1.0' );
	assert.ok( Math.abs( xv[ 3 ] ) < 1e-15, 'X at offset 1 imag should be 0' );

	// Set X[1] = 2+3i (simulating A*X where A=(2+3i))
	xv[ 2 ] = 2.0;
	xv[ 3 ] = 3.0;

	zlacn2.strided( N, V, 1, 1, X, 1, 1, EST, KASE, ISAVE, 1, 0 );
	assert.strictEqual( KASE[ 0 ], 0 );
	assert.ok( Math.abs( EST[ 0 ] - Math.sqrt( 13 ) ) < 1e-10, 'est should be sqrt(13)' );
});

test( 'zlacn2: cycling detection works (EST does not increase)', function t() {
	// Use a 2x2 matrix where the estimate stabilizes quickly
	// A = [[1,0],[0,1]] (identity) — estimate should converge to 1 quickly
	const entries = [
		[ [1, 0], [0, 0] ],
		[ [0, 0], [1, 0] ]
	];
	const A = buildMatrix( 2, entries );
	const result = runEstimate( 2, A );
	assert.ok( Math.abs( result.est - 1.0 ) < 1e-10, 'est should be 1.0' );

	// Cycling detection should terminate iterations
	assert.ok( result.iterations <= 20, 'should terminate' );
});

test( 'zlacn2: purely imaginary matrix', function t() {
	// A = [[0+3i, 0], [0, 0+7i]]
	// 1-norm = max(3, 7) = 7
	const entries = [
		[ [0, 3], [0, 0] ],
		[ [0, 0], [0, 7] ]
	];
	const A = buildMatrix( 2, entries );
	const result = runEstimate( 2, A );
	assert.ok( Math.abs( result.est - 7.0 ) < 1e-10, 'est should be 7.0, got ' + result.est );
});

test( 'zlacn2: scaled identity matrix', function t() {
	// A = 100*I (3x3). 1-norm = 100
	const entries = [
		[ [100, 0], [0, 0], [0, 0] ],
		[ [0, 0], [100, 0], [0, 0] ],
		[ [0, 0], [0, 0], [100, 0] ]
	];
	const A = buildMatrix( 3, entries );
	const result = runEstimate( 3, A );
	assert.ok( Math.abs( result.est - 100.0 ) < 1e-8, 'est should be 100.0, got ' + result.est );
});

test( 'zlacn2: zero row in A (A*X has a zero component, which is replaced by 1)', function t() {
	// A = [ 1 2 ; 0 0 ]: A*X = [ 1.5, 0 ], so X(2) has |X(2)| <= SAFMIN and is set to ONE; 1-norm = 2.
	const A = buildMatrix( 2, [
		[ [ 1, 0 ], [ 2, 0 ] ],
		[ [ 0, 0 ], [ 0, 0 ] ]
	]);
	const result = runEstimate( 2, A );
	assert.strictEqual( result.est, 2.0 );
});

test( 'zlacn2: second power-iteration step (ISAVE(3) incremented) finds the exact 1-norm', function t() {
	// Column-major interleaved; the first A**H*X step selects column 2, the next one column 1 (label 90 -> 50 loop).
	const A = new Float64Array( [ 1, -3, -3, -3, 2, -2, -2, 3, -3, 2, 1, -1, 3, 1, -1, -2, 3, 0 ] );
	let norm = 0.0;
	let i;
	for ( i = 0; i < 3; i++ ) {
		norm += Math.hypot( A[ 2 * i ], A[ ( 2 * i ) + 1 ] );
	}
	// norm = max column sum = column 1 sum
	const result = runEstimate( 3, A );
	assert.ok( Math.abs( result.est - norm ) <= 1e-14 * norm, 'est = ' + result.est + ', expected ' + norm );
	assert.strictEqual( result.iterations, 7 );
});

test( 'zlacn2: alternating-sign test vector gives a larger estimate (label 120, TEMP > EST)', function t() {
	// Column-major interleaved 3x3 matrix whose power iteration stalls at column 1 (sum 4.65...).
	const A = new Float64Array( [ 1, -1, -1, 2, -1, 0, 0, -3, 3, -3, -3, 1, -3, 2, -2, 2, 1, -1 ] );
	const xalt = [ 1.0, -1.5, 2.0 ];
	let expected = 0.0;
	let re;
	let im;
	let i;
	let j;
	for ( i = 0; i < 3; i++ ) {
		re = 0.0;
		im = 0.0;
		for ( j = 0; j < 3; j++ ) {
			re += A[ 2 * ( ( j * 3 ) + i ) ] * xalt[ j ];
			im += A[ ( 2 * ( ( j * 3 ) + i ) ) + 1 ] * xalt[ j ];
		}
		expected += Math.hypot( re, im );
	}
	expected = 2.0 * expected / 9.0;
	const result = runEstimate( 3, A );
	assert.ok( expected > 4.66, 'alternating-sign estimate beats the power iteration' );
	assert.ok( Math.abs( result.est - expected ) <= 1e-14 * expected, 'est = ' + result.est + ', expected ' + expected );
});

test( 'zlacn2: stops at ITMAX = 5 iterations, then takes the alternating-sign vector', function t() {
	// An operator that never lets the estimate converge: each product with a unit vector grows, and each `A**H * sign(x)` puts its largest entry at a new index. The reference iterates while ITER < ITMAX (ITER starts at 2), so after three more unit vectors it falls through to the alternating-sign test vector X(i) = (-1)**(i+1) * (1 + (i-1)/(N-1)).
	const N = 4;
	const V = new Complex128Array( N );
	const X = new Complex128Array( N );
	const xv = reinterpret( X, 0 );
	const EST = new Float64Array( 1 );
	const KASE = new Int32Array( 1 );
	const ISAVE = new Int32Array( 3 );
	let units = 0;
	let calls = 0;
	let alt = null;
	let r = 0;
	let i;
	while ( true ) {
		zlacn2.strided( N, V, 1, 0, X, 1, 0, EST, KASE, ISAVE, 1, 0 );
		calls += 1;
		if ( KASE[ 0 ] === 0 ) {
			break;
		}
		if ( KASE[ 0 ] === 1 ) {
			if ( ISAVE[ 0 ] === 3 ) {
				units += 1;
			}
			if ( ISAVE[ 0 ] === 5 ) {
				alt = Array.from( xv );
			}
			r += 1;
			for ( i = 0; i < N; i++ ) {
				xv[ 2 * i ] = Math.pow( 10.0, r );
				xv[ ( 2 * i ) + 1 ] = 0.0;
			}
		} else {
			for ( i = 0; i < N; i++ ) {
				xv[ 2 * i ] = 1.0;
				xv[ ( 2 * i ) + 1 ] = 0.0;
			}
			xv[ 2 * ( r % N ) ] = 2.0;
		}
		assert.ok( calls < 40, 'estimator terminates' );
	}
	assert.strictEqual( units, 4, 'unit vectors (first, then three iterations)' );
	assert.strictEqual( calls, 12, 'reverse-communication calls' );
	assert.deepStrictEqual( alt, [ 1.0, 0.0, -( 1.0 + ( 1.0 / 3.0 ) ), 0.0, 1.0 + ( 2.0 / 3.0 ), 0.0, -2.0, 0.0 ] );
});
