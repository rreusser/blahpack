/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgbtrf from './../../dgbtrf/lib/strided.js';
import dgbcon from './../lib/strided.js';
import TRIDIAG_1NORM from './fixtures/tridiag_1norm.json' with { type: 'json' };
import TRIDIAG_INORM from './fixtures/tridiag_inorm.json' with { type: 'json' };
import KL2_KU1_1NORM from './fixtures/kl2_ku1_1norm.json' with { type: 'json' };
import N_ZERO from './fixtures/n_zero.json' with { type: 'json' };
import N_ONE from './fixtures/n_one.json' with { type: 'json' };
import ANORM_ZERO from './fixtures/anorm_zero.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// Build the dgbtrf storage (LDAB = 2*KL + KU + 1 rows, N cols, column-major).
// A is given as N-by-N column-major.
function bandStore( A, N, kl, ku ) {
	const LDAB = (2 * kl) + ku + 1;
	const AB = new Float64Array( LDAB * N );
	let i, j;

	// Fortran convention: AB(KL+KU+1+i-j, j) = A(i,j) for max(1,j-KU) <= i <= min(M,j+KL)

	// 0-based: row index in AB = kl + ku + i - j, column = j
	for ( j = 0; j < N; j++ ) {
		const iLo = Math.max( 0, j - ku );
		const iHi = Math.min( N - 1, j + kl );
		for ( i = iLo; i <= iHi; i++ ) {
			AB[ (j * LDAB) + (kl + ku + i - j) ] = A[ (j * N) + i ];
		}
	}
	return AB;
}

// 1-norm of dense matrix in column-major (max col sum)
function norm1Dense( A, N ) {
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

function normInfDense( A, N ) {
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


// Dense column-major 4x4 matrices from test/fortran/test_dgbcon.f90:
const TRIDIAG4 = [ 4.0, 1.0, 0.0, 0.0, 1.0, 5.0, 1.0, 0.0, 0.0, 2.0, 6.0, 2.0, 0.0, 0.0, 1.0, 7.0 ];
const KL2KU1 = [ 5.0, 2.0, 1.0, 0.0, 1.0, 6.0, 1.0, 2.0, 0.0, 2.0, 7.0, 3.0, 0.0, 0.0, 1.0, 8.0 ];

// Factor A with dgbtrf, then call dgbcon, as the Fortran program does.
function factorAndCon( norm, A, N, kl, ku, anorm ) {
	const LDAB = (2 * kl) + ku + 1;
	const AB = bandStore( new Float64Array( A ), N, kl, ku );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const info = dgbcon( norm, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	return {
		'info': info,
		'rcond': rcond[ 0 ]
	};
}


// TESTS //

test( 'dgbcon: tridiag_1norm', function t() {
	const tc = TRIDIAG_1NORM;
	assert.strictEqual( norm1Dense( TRIDIAG4, 4 ), tc.anorm, 'anorm' );
	const out = factorAndCon( 'one-norm', TRIDIAG4, 4, 1, 1, tc.anorm );
	assert.strictEqual( out.info, tc.info, 'info' );
	assert.ok( close( out.rcond, tc.rcond, 1e-14 ), 'rcond ' + out.rcond + ' vs ' + tc.rcond );
});

test( 'dgbcon: tridiag_Inorm', function t() {
	const tc = TRIDIAG_INORM;
	assert.strictEqual( normInfDense( TRIDIAG4, 4 ), tc.anorm, 'anorm' );
	const out = factorAndCon( 'inf-norm', TRIDIAG4, 4, 1, 1, tc.anorm );
	assert.strictEqual( out.info, tc.info, 'info' );
	assert.ok( close( out.rcond, tc.rcond, 1e-14 ), 'rcond ' + out.rcond + ' vs ' + tc.rcond );
});

test( 'dgbcon: kl2_ku1_1norm', function t() {
	const tc = KL2_KU1_1NORM;
	assert.strictEqual( norm1Dense( KL2KU1, 4 ), tc.anorm, 'anorm' );
	const out = factorAndCon( 'one-norm', KL2KU1, 4, 2, 1, tc.anorm );
	assert.strictEqual( out.info, tc.info, 'info' );
	assert.ok( close( out.rcond, tc.rcond, 1e-14 ), 'rcond ' + out.rcond + ' vs ' + tc.rcond );
});

test( 'dgbcon: n_zero', function t() {
	const tc = N_ZERO;
	const rcond = new Float64Array( 1 );
	const info = dgbcon( 'one-norm', 0, 0, 0, new Float64Array( 1 ), 1, 1, 0, new Int32Array( 10 ), 1, 0, 0.0, rcond, new Float64Array( 100 ), 1, 0, new Int32Array( 10 ), 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'dgbcon: n_one', function t() {
	const tc = N_ONE;
	const out = factorAndCon( 'one-norm', [ 3.0 ], 1, 0, 0, 3.0 );
	assert.strictEqual( out.info, tc.info, 'info' );
	assert.ok( close( out.rcond, tc.rcond, 1e-14 ), 'rcond ' + out.rcond + ' vs ' + tc.rcond );
});

test( 'dgbcon: anorm_zero', function t() {
	const tc = ANORM_ZERO;
	const out = factorAndCon( 'one-norm', TRIDIAG4, 4, 1, 1, 0.0 );
	assert.strictEqual( out.info, tc.info, 'info' );
	assert.strictEqual( out.rcond, tc.rcond, 'rcond' );
});

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dgbcon, 'function', 'main export is a function' );
});

test( 'dgbcon: throws TypeError for invalid norm', function t() {
	assert.throws( function throws() {
		dgbcon( 'invalid', 3, 1, 1, new Float64Array( 12 ), 1, 4, 0, new Int32Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 );
	}, TypeError );
});

test( 'dgbcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dgbcon( 'one-norm', -1, 1, 1, new Float64Array( 12 ), 1, 4, 0, new Int32Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 );
	}, RangeError );
});

test( 'dgbcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	const info = dgbcon( 'one-norm', 0, 0, 0, new Float64Array( 0 ), 1, 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'dgbcon: anorm=0 returns rcond=0', function t() {
	const N = 3;
	const kl = 0;
	const ku = 0;
	const LDAB = (2 * kl) + ku + 1;
	const AB = new Float64Array( LDAB * N );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, 0.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dgbcon: KL=0 KU=0 (diagonal) 4x4', function t() {
	const N = 4;
	const kl = 0;
	const ku = 0;

	// A = diag(4,3,2,1)
	const Adense = new Float64Array( N * N );
	Adense[ 0 ] = 4.0;
	Adense[ 5 ] = 3.0;
	Adense[ 10 ] = 2.0;
	Adense[ 15 ] = 1.0;
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );

	// rcond = 1/(4*1) = 0.25
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dgbcon: KL=1 KU=1 (tridiagonal) 5x5', function t() {
	const N = 5;
	const kl = 1;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 4.0;
		if ( i < N - 1 ) {
			Adense[ (i * N) + (i + 1) ] = 1.0;
			Adense[ ((i + 1) * N) + i ] = 1.0;
		}
	}
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dgbcon: KL=1 KU=1 (tridiagonal) 5x5 inf-norm', function t() {
	const N = 5;
	const kl = 1;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 4.0;
		if ( i < N - 1 ) {
			Adense[ (i * N) + (i + 1) ] = 1.0;
			Adense[ ((i + 1) * N) + i ] = 1.0;
		}
	}
	const anorm = normInfDense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'inf-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgbcon: KL=2 KU=1 5x5', function t() {
	const N = 5;
	const kl = 2;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 4.0;
	}
	for ( i = 0; i < N - 1; i++ ) {
		Adense[ (i * N) + (i + 1) ] = 1.0; // superdiag
		Adense[ ((i + 1) * N) + i ] = 1.0; // subdiag1
	}
	for ( i = 0; i < N - 2; i++ ) {
		Adense[ ((i + 2) * N) + i ] = 0.5; // subdiag2
	}
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgbcon: KL=N-1 KU=N-1 (full) 4x4', function t() {
	const N = 4;
	const kl = N - 1;
	const ku = N - 1;
	const Adense = new Float64Array([
		4.0, 1.0, 0.0, 0.0,
		1.0, 4.0, 1.0, 0.0,
		0.0, 1.0, 4.0, 1.0,
		0.0, 0.0, 1.0, 4.0
	]);
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgbcon: KL=1 KU=1 6x6 ill-conditioned', function t() {
	const N = 6;
	const kl = 1;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;

	// near-singular tridiagonal: small diagonal compared to off-diagonals
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 1.0001;
		if ( i < N - 1 ) {
			Adense[ (i * N) + (i + 1) ] = 1.0;
			Adense[ ((i + 1) * N) + i ] = 1.0;
		}
	}
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] >= 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dgbcon: KL=0 KU=0 N=1 (degenerate diagonal)', function t() {
	const N = 1;
	const kl = 0;
	const ku = 0;
	const LDAB = (2 * kl) + ku + 1;
	const AB = new Float64Array( LDAB * N );
	AB[ 0 ] = 5.0;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, 5.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );

	// 1x1 with A=[5] gives rcond = 1/(5*0.2) = 1
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dgbcon: KL=0 KU=0 5x5 inf-norm diagonal', function t() {
	const N = 5;
	const kl = 0;
	const ku = 0;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = i + 1;
	}
	const anorm = normInfDense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'inf-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );

	// rcond = 1/(5 * 1) = 0.2
	assert.ok( close( rcond[ 0 ], 0.2, 1e-9 ) );
});

test( 'dgbcon: tridiagonal 7x7 exercises full reverse-comm loop', function t() {
	const N = 7;
	const kl = 1;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 3.0;
	}
	for ( i = 0; i < N - 1; i++ ) {
		Adense[ (i * N) + (i + 1) ] = -1.0;
		Adense[ ((i + 1) * N) + i ] = -1.0;
	}
	const anorm = norm1Dense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'one-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgbcon: tridiagonal 7x7 inf-norm', function t() {
	const N = 7;
	const kl = 1;
	const ku = 1;
	const Adense = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Adense[ (i * N) + i ] = 3.0;
	}
	for ( i = 0; i < N - 1; i++ ) {
		Adense[ (i * N) + (i + 1) ] = -1.0;
		Adense[ ((i + 1) * N) + i ] = -1.0;
	}
	const anorm = normInfDense( Adense, N );
	const AB = bandStore( Adense, N, kl, ku );
	const LDAB = (2 * kl) + ku + 1;
	const IPIV = new Int32Array( N );
	dgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dgbcon( 'inf-norm', N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dgbcon: estimate overflow on a later iteration bails out with rcond=0 (GO TO 40)', function t() {
	var rcond;
	var iwork;
	var IPIV;
	var work;
	var info;
	var AB;
	var a;

	// KL=0, KU=1, U = [[a,1],[0,a]] in band storage (LDAB=2): the first solve yields |x| ~ 0.5/a^2 < 1/SMLNUM, the second yields ~1/a^2 > 1/SMLNUM, so the estimator bails with a nonzero EST; the reference leaves RCOND = 0:
	a = 1.2e-154;
	AB = new Float64Array( [ 0.0, a, 1.0, a ] );
	IPIV = new Int32Array( [ 0, 1 ] );
	rcond = new Float64Array( 1 );
	work = new Float64Array( 6 );
	iwork = new Int32Array( 2 );
	info = dgbcon( 'one-norm', 2, 0, 1, AB, 1, 2, 0, IPIV, 1, 0, 1.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
	info = dgbcon( 'inf-norm', 2, 0, 1, AB, 1, 2, 0, IPIV, 1, 0, 1.0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});
