/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgetrf from './../../dgetrf/lib/strided.js';
import dlange from './../../dlange/lib/strided.js';
import dgecon from './../lib/strided.js';
import dgeconWrapper from './../lib/dgecon.js';
import WELL_COND_1NORM from './fixtures/well_cond_1norm.json' with { type: 'json' };
import WELL_COND_INORM from './fixtures/well_cond_inorm.json' with { type: 'json' };
import IDENTITY from './fixtures/identity.json' with { type: 'json' };
import ILL_COND from './fixtures/ill_cond.json' with { type: 'json' };
import SINGULAR from './fixtures/singular.json' with { type: 'json' };
import N_ZERO from './fixtures/n_zero.json' with { type: 'json' };
import ANORM_ZERO from './fixtures/anorm_zero.json' with { type: 'json' };
import X4_1NORM from './fixtures/4x4_1norm.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// 1-norm of an N-by-N column-major matrix (max column sum of |.|)
function norm1( A, N ) {
	let maxs = 0.0;
	let s, i, j;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < N; i++ ) {
			s += Math.abs( A[ (j * N) + i ] );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}

// inf-norm of an N-by-N column-major matrix (max row sum)
function normInf( A, N ) {
	let maxs = 0.0;
	let s, i, j;
	for ( i = 0; i < N; i++ ) {
		s = 0.0;
		for ( j = 0; j < N; j++ ) {
			s += Math.abs( A[ (j * N) + i ] );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}


// FIXTURES //

// Inputs from test/fortran/test_dgecon.f90 (column-major, N-by-N); `norm` is the norm passed to both dlange and dgecon:
const SYM3 = [ 4.0, 1.0, 1.0, 1.0, 3.0, 1.0, 1.0, 1.0, 2.0 ];
const CASES = [
	{ fixture: WELL_COND_1NORM, norm: 'one-norm', N: 3, A: SYM3 },
	{ fixture: WELL_COND_INORM, norm: 'inf-norm', N: 3, A: SYM3 },
	{ fixture: IDENTITY, norm: 'one-norm', N: 3, A: [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] },
	{ fixture: ILL_COND, norm: 'one-norm', N: 3, A: [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0e-15 ] },
	{ fixture: SINGULAR, norm: 'one-norm', N: 3, A: [ 1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 3.0, 6.0, 9.0 ] },
	{ fixture: X4_1NORM, norm: 'one-norm', N: 4, A: [ 5.0, 1.0, 0.0, 0.0, 1.0, 4.0, 1.0, 0.0, 0.0, 1.0, 3.0, 1.0, 0.0, 0.0, 1.0, 2.0 ] }
];


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dgecon, 'function', 'main export is a function' );
});

test( 'dgecon: throws TypeError for invalid norm', function t() {
	assert.throws( function throws() {
		dgecon( 'invalid', 2, new Float64Array( 4 ), 1, 2, 0, 1, new Float64Array( 1 ), new Float64Array( 8 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dgecon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgecon( 'one-norm', -1, new Float64Array( 4 ), 1, 2, 0, 1, new Float64Array( 1 ), new Float64Array( 8 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dgecon: N=0 quick return', function t() {
	const rcond = new Float64Array( 1 );
	const info = dgecon( 'one-norm', 0, new Float64Array( 0 ), 1, 1, 0, 0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'dgecon: N=0 sets rcond = 1, as the reference and the layout wrapper do (ticket 0074)', function t() {
	const rcond = new Float64Array( [ 0.5 ] );
	const rcondW = new Float64Array( [ 0.5 ] );
	const info = dgecon( 'one-norm', 0, new Float64Array( 0 ), 1, 1, 0, 2.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	const infoW = dgeconWrapper( 'column-major', 'one-norm', 0, new Float64Array( 0 ), 1, 2.0, rcondW, null, null );
	assert.strictEqual( info, infoW );
	assert.strictEqual( rcond[ 0 ], 1.0 );
	assert.strictEqual( rcond[ 0 ], rcondW[ 0 ] );
});

test( 'dgecon: anorm=0 returns rcond=0', function t() {
	const N = 3;
	const A = new Float64Array( N * N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dgecon( 'one-norm', N, A, 1, N, 0, 0.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dgecon: identity 3x3 (well-conditioned, rcond=1)', function t() {
	const N = 3;
	const A = new Float64Array( N * N );
	A[ 0 ] = 1.0;
	A[ 4 ] = 1.0;
	A[ 8 ] = 1.0;
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dgecon: identity 4x4 inf-norm', function t() {
	const N = 4;
	const A = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		A[ (i * N) + i ] = 1.0;
	}
	const anorm = normInf( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'inf-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dgecon: diagonal 4x4 (1-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N * N );
	A[ 0 ] = 4.0;
	A[ 5 ] = 3.0;
	A[ 10 ] = 2.0;
	A[ 15 ] = 1.0;
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dgecon: diagonal 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N * N );
	A[ 0 ] = 4.0;
	A[ 5 ] = 3.0;
	A[ 10 ] = 2.0;
	A[ 15 ] = 1.0;
	const anorm = normInf( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'inf-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dgecon: well-conditioned 3x3 (1-norm)', function t() {
	const N = 3;
	const A = new Float64Array( [ 2.0, 1.0, 0.0, 1.0, 2.0, 1.0, 0.0, 1.0, 2.0 ] );
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dgecon: well-conditioned 4x4 (1-norm)', function t() {
	const N = 4;
	const A = new Float64Array([
		4.0, 1.0, 0.0, 0.0,
		1.0, 4.0, 1.0, 0.0,
		0.0, 1.0, 4.0, 1.0,
		0.0, 0.0, 1.0, 4.0
	]);
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'dgecon: ill-conditioned Hilbert 4x4 (small rcond)', function t() {
	const N = 4;
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ (j * N) + i ] = 1.0 / ( i + j + 1 );
		}
	}
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] >= 0.0 && rcond[ 0 ] < 0.001, 'rcond should be small' );
});

test( 'dgecon: 5x5 well-conditioned (1-norm)', function t() {
	const N = 5;
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i === j ) {
				A[ (j * N) + i ] = 5.0;
			} else if ( Math.abs( i - j ) === 1 ) {
				A[ (j * N) + i ] = 1.0;
			}
		}
	}
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.3 );
});

test( 'dgecon: 5x5 well-conditioned (inf-norm)', function t() {
	const N = 5;
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i === j ) {
				A[ (j * N) + i ] = 5.0;
			} else if ( Math.abs( i - j ) === 1 ) {
				A[ (j * N) + i ] = 1.0;
			}
		}
	}
	const anorm = normInf( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'inf-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.3 );
});

test( 'dgecon: anorm = NaN returns info=-5, rcond=NaN', function t() {
	const N = 3;
	const A = new Float64Array( N * N );
	A[ 0 ] = 1.0;
	A[ 4 ] = 1.0;
	A[ 8 ] = 1.0;
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, NaN, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, -5 );
	assert.ok( isNaN( rcond[ 0 ] ) );
});

test( 'dgecon: anorm = +Infinity returns info=-5', function t() {
	const N = 3;
	const A = new Float64Array( N * N );
	A[ 0 ] = 1.0;
	A[ 4 ] = 1.0;
	A[ 8 ] = 1.0;
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, Infinity, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, -5 );
});

test( 'dgecon: 6x6 diagonally-dominant matrix exercises full reverse-comm loop', function t() {
	const N = 6;
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i === j ) {
				A[ (j * N) + i ] = 10.0;
			} else {
				A[ (j * N) + i ] = ( ((i * 3) + (j * 7)) % 5 ) - 2;
			}
		}
	}
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgecon: 6x6 diagonally-dominant matrix (inf-norm)', function t() {
	const N = 6;
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i === j ) {
				A[ (j * N) + i ] = 10.0;
			} else {
				A[ (j * N) + i ] = ( ((i * 3) + (j * 7)) % 5 ) - 2;
			}
		}
	}
	const anorm = normInf( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'inf-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgecon: extremely ill-conditioned (near singular)', function t() {
	// A near-singular matrix: a small perturbation of a singular one.
	// Should still produce info=0 with very small rcond.
	const N = 4;
	const A = new Float64Array([
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0,
		1.0, 1.0, 1.0, 1.0 + 1e-14
	]);
	const anorm = norm1( A, N );
	const IPIV = new Int32Array( N );
	const work = new Float64Array( 4 * N );
	const iwork = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	dgetrf( N, N, A, 1, N, 0, IPIV, 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );

	// Could return 0 with tiny rcond, or 1 if rcond=NaN/overflows.
	assert.ok( info === 0 || info === 1 );
});

test( 'dgecon: estimate overflow on a later iteration bails out with rcond=0 (GO TO 20)', function t() {
	var iwork;
	var rcond;
	var work;
	var info;
	var A;
	var a;

	// U = [[a,1],[0,a]] (L = I): the first solve yields |x| ~ 0.5/a^2 < 1/SMLNUM, the second (sign-vector right-hand side) yields ~1/a^2 > 1/SMLNUM, so the estimator bails with a nonzero EST; the reference leaves RCOND = 0:
	a = 1.2e-154;
	A = new Float64Array( [ a, 0.0, 1.0, a ] );
	rcond = new Float64Array( 1 );
	work = new Float64Array( 8 );
	iwork = new Int32Array( 2 );
	info = dgecon( 'one-norm', 2, A, 1, 2, 0, 1.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
	info = dgecon( 'inf-norm', 2, A, 1, 2, 0, 1.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dgecon: IWORK one element shorter than the declared N throws RangeError (ticket 0107)', function t() {
	const N = 3;
	const A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 4.0, 1.0, 0.0, 1.0, 4.0 ] );
	function call( IWORK, offsetIWork ) {
		return dgecon( 'one-norm', N, A, 1, N, 0, 6.0, new Float64Array( 1 ), new Float64Array( 4 * N ), 1, 0, IWORK, 1, offsetIWork ); // eslint-disable-line max-len
	}
	assert.throws( function short() {
		call( new Int32Array( N - 1 ), 0 );
	}, /IWORK array must have at least 3 elements from offset 0/ );
	assert.throws( function shortFromOffset() {
		call( new Int32Array( N ), 1 );
	}, /IWORK array must have at least 3 elements from offset 1/ );
	assert.doesNotThrow( function atMinimum() {
		call( new Int32Array( N + 1 ), 1 );
	});
	assert.doesNotThrow( function zeroDimension() {
		dgecon( 'one-norm', 0, A, 1, 1, 0, 0.0, new Float64Array( 1 ), new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	});
});

test( 'dgecon: reference fixtures (dlange + dgetrf + dgecon)', function t() {
	let rcond, iwork, IPIV, anorm, work, info, tc, A, i;
	for ( i = 0; i < CASES.length; i++ ) {
		tc = CASES[ i ];
		A = new Float64Array( tc.A );
		work = new Float64Array( 4 * tc.N );
		anorm = dlange( tc.norm, tc.N, tc.N, A, 1, tc.N, 0, work, 1, 0 );
		assert.ok( close( anorm, tc.fixture.anorm, 1e-14 ), tc.fixture.name + ': anorm' );
		IPIV = new Int32Array( tc.N );
		iwork = new Int32Array( tc.N );
		rcond = new Float64Array( 1 );
		dgetrf( tc.N, tc.N, A, 1, tc.N, 0, IPIV, 1, 0 );
		info = dgecon( tc.norm, tc.N, A, 1, tc.N, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
		assert.strictEqual( info, tc.fixture.info, tc.fixture.name + ': info' );
		assert.ok( close( rcond[ 0 ], tc.fixture.rcond, 1e-14 ), tc.fixture.name + ': rcond ' + rcond[ 0 ] + ' vs ' + tc.fixture.rcond );
	}
});

test( 'dgecon: reference fixture n_zero (quick return)', function t() {
	const rcond = new Float64Array( [ 0.5 ] );
	const info = dgecon( 'one-norm', 0, new Float64Array( 1 ), 1, 1, 0, 0.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, N_ZERO.info );
	assert.strictEqual( rcond[ 0 ], N_ZERO.rcond );
});

test( 'dgecon: reference fixture anorm_zero (factored identity, anorm = 0)', function t() {
	const N = 3;
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
	const rcond = new Float64Array( [ 0.5 ] );
	dgetrf( N, N, A, 1, N, 0, new Int32Array( N ), 1, 0 );
	const info = dgecon( 'one-norm', N, A, 1, N, 0, 0.0, rcond, new Float64Array( 4 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, ANORM_ZERO.info );
	assert.strictEqual( rcond[ 0 ], ANORM_ZERO.rcond );
});
