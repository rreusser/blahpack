/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztbcon from './../lib/strided.js';
import upperNonunit1normK2 from './fixtures/upper_nonunit_1norm_k2.json' with { type: 'json' };
import upperNonunitInormK2 from './fixtures/upper_nonunit_inorm_k2.json' with { type: 'json' };
import lowerNonunit1normK2 from './fixtures/lower_nonunit_1norm_k2.json' with { type: 'json' };
import lowerNonunitInormK2 from './fixtures/lower_nonunit_inorm_k2.json' with { type: 'json' };
import upperUnit1normK1 from './fixtures/upper_unit_1norm_k1.json' with { type: 'json' };
import lowerUnitInormK1 from './fixtures/lower_unit_inorm_k1.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import identityK0 from './fixtures/identity_k0.json' with { type: 'json' };
import upperNonunitK11norm from './fixtures/upper_nonunit_k1_1norm.json' with { type: 'json' };
import upperNonunitK1Inorm from './fixtures/upper_nonunit_k1_inorm.json' with { type: 'json' };
import lowerNonunitK11norm from './fixtures/lower_nonunit_k1_1norm.json' with { type: 'json' };
import lowerNonunitK1Inorm from './fixtures/lower_nonunit_k1_inorm.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// Build upper-band Complex128Array from a real N-by-N column-major matrix.
// LDAB = KD+1; AB[KD + i - j, j] = A[i,j] for max(0,j-KD) <= i <= j.
function packUpperBandReal( A, N, KD ) {
	const LDAB = KD + 1;
	const AB = new Complex128Array( LDAB * N );
	const v = reinterpret( AB, 0 );
	let i, j, idx;
	for ( j = 0; j < N; j++ ) {
		const ilo = Math.max( 0, j - KD );
		for ( i = ilo; i <= j; i++ ) {
			idx = (KD + i - j) + j*LDAB;
			v[ 2*idx ] = A[ i + j*N ];
			v[ 2*idx + 1 ] = 0.0;
		}
	}
	return AB;
}

function packLowerBandReal( A, N, KD ) {
	const LDAB = KD + 1;
	const AB = new Complex128Array( LDAB * N );
	const v = reinterpret( AB, 0 );
	let i, j, idx;
	for ( j = 0; j < N; j++ ) {
		const ihi = Math.min( N-1, j + KD );
		for ( i = j; i <= ihi; i++ ) {
			idx = (i - j) + j*LDAB;
			v[ 2*idx ] = A[ i + j*N ];
			v[ 2*idx + 1 ] = 0.0;
		}
	}
	return AB;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof ztbcon, 'function', 'main export is a function' );
});

test( 'ztbcon: throws TypeError for invalid uplo', function t() {
	const AB = new Complex128Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 4 );
	const rwork = new Float64Array( 2 );
	assert.throws( function throws() {
		ztbcon( 'one-norm', 'invalid', 'non-unit', 2, 0, AB, 1, 1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	}, TypeError );
});

test( 'ztbcon: throws TypeError for invalid diag', function t() {
	const AB = new Complex128Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 4 );
	const rwork = new Float64Array( 2 );
	assert.throws( function throws() {
		ztbcon( 'one-norm', 'upper', 'invalid', 2, 0, AB, 1, 1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	}, TypeError );
});

test( 'ztbcon: throws RangeError for negative N', function t() {
	const AB = new Complex128Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 4 );
	const rwork = new Float64Array( 2 );
	assert.throws( function throws() {
		ztbcon( 'one-norm', 'upper', 'non-unit', -1, 0, AB, 1, 1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	}, RangeError );
});

test( 'ztbcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', 0, 0, new Complex128Array( 0 ), 1, 1, 0, rcond, new Complex128Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( info, nZero.info );
	assert.strictEqual( rcond[ 0 ], nZero.rcond );
});

test( 'ztbcon: zero matrix returns rcond=0', function t() {
	const N = 3;
	const KD = 0;
	const AB = new Complex128Array( (KD+1)*N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'ztbcon: identity 3x3 KD=0 upper non-unit (one-norm)', function t() {
	const N = 3;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AB = packUpperBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, identityK0.info );
	assert.ok( close( rcond[ 0 ], identityK0.rcond, 1e-14 ) );
});

test( 'ztbcon: identity 3x3 KD=0 upper non-unit (inf-norm)', function t() {
	const N = 3;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AB = packUpperBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'inf-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'ztbcon: upper unit KD=1 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packUpperBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: upper unit KD=1 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packUpperBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'inf-norm', 'upper', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: lower non-unit diagonal KD=0 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const AB = packLowerBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'ztbcon: lower non-unit diagonal KD=0 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const AB = packLowerBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'inf-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'ztbcon: lower unit KD=1 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packLowerBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'lower', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: lower unit KD=1 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packLowerBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'inf-norm', 'lower', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: ill-conditioned KD=0 (small rcond)', function t() {
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 5 ] = 1e-6; A[ 10 ] = 1.0; A[ 15 ] = 1.0;
	const AB = packUpperBandReal( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] < 1e-5 );
});

test( 'ztbcon: well-conditioned upper KD=2 5x5 complex (one-norm)', function t() {
	const N = 5;
	const KD = 2;
	const LDAB = KD + 1;
	const AB = new Complex128Array( LDAB * N );
	const v = reinterpret( AB, 0 );
	let i, j, idx;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			idx = (KD + i - j) + j*LDAB;
			if ( i === j ) {
				v[ 2*idx ] = 5.0; v[ 2*idx + 1 ] = 0.5;
			} else if ( j - i === 1 ) {
				v[ 2*idx ] = 1.0; v[ 2*idx + 1 ] = 0.2;
			} else if ( j - i === 2 ) {
				v[ 2*idx ] = 0.5; v[ 2*idx + 1 ] = 0.0;
			}
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, LDAB, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: well-conditioned lower KD=2 5x5 complex (inf-norm)', function t() {
	const N = 5;
	const KD = 2;
	const LDAB = KD + 1;
	const AB = new Complex128Array( LDAB * N );
	const v = reinterpret( AB, 0 );
	let i, j, idx;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			idx = (i - j) + j*LDAB;
			if ( i === j ) {
				v[ 2*idx ] = 5.0; v[ 2*idx + 1 ] = 0.5;
			} else if ( i - j === 1 ) {
				v[ 2*idx ] = 1.0; v[ 2*idx + 1 ] = 0.2;
			} else if ( i - j === 2 ) {
				v[ 2*idx ] = 0.5; v[ 2*idx + 1 ] = 0.0;
			}
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'inf-norm', 'lower', 'non-unit', N, KD, AB, 1, LDAB, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'ztbcon: 6x6 dense complex upper KD=5 exercises reverse-comm loop', function t() {
	const N = 6;
	const KD = 5;
	const LDAB = KD + 1;
	const AB = new Complex128Array( LDAB * N );
	const v = reinterpret( AB, 0 );
	let i, j, idx;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			idx = (KD + i - j) + j*LDAB;
			if ( i === j ) {
				v[ 2*idx ] = 5.0; v[ 2*idx + 1 ] = 0.5;
			} else {
				v[ 2*idx ] = ( ((i*3) + (j*7)) % 5 ) - 2;
				v[ 2*idx + 1 ] = ( ((i*5) + (j*3)) % 3 ) - 1;
			}
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, LDAB, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'ztbcon: N=1 KD=0 upper non-unit', function t() {
	const N = 1;
	const KD = 0;
	const AB = new Complex128Array( 1 );
	const v = reinterpret( AB, 0 );
	v[ 0 ] = 2.0; v[ 1 ] = 0.0;
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const rwork = new Float64Array( N );
	const info = ztbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, rwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

// Band matrices from test/fortran/test_ztbcon.f90: each `band` is column-major (LDAB = KD+1) as [re, im] pairs; unused/unreferenced slots hold the values the Fortran test stores there.
const FORTRAN_CASES = [
	{ tc: upperNonunit1normK2, norm: 'one-norm', uplo: 'upper', diag: 'non-unit', N: 4, KD: 2, band: [ 0, 0, 0, 0, 4, 1, 0, 0, 1, 1, 3, 0, 0.5, 0, 1, -1, 2, 1, 0.5, 1, 1, 0, 3, -1 ] },
	{ tc: upperNonunitInormK2, norm: 'inf-norm', uplo: 'upper', diag: 'non-unit', N: 4, KD: 2, band: [ 0, 0, 0, 0, 4, 1, 0, 0, 1, 1, 3, 0, 0.5, 0, 1, -1, 2, 1, 0.5, 1, 1, 0, 3, -1 ] },
	{ tc: lowerNonunit1normK2, norm: 'one-norm', uplo: 'lower', diag: 'non-unit', N: 4, KD: 2, band: [ 3, 1, 1, 0, 0.5, 1, 4, -1, 1, -1, 0.5, 0, 2, 0, 1, 1, 0, 0, 3, 1, 0, 0, 0, 0 ] },
	{ tc: lowerNonunitInormK2, norm: 'inf-norm', uplo: 'lower', diag: 'non-unit', N: 4, KD: 2, band: [ 3, 1, 1, 0, 0.5, 1, 4, -1, 1, -1, 0.5, 0, 2, 0, 1, 1, 0, 0, 3, 1, 0, 0, 0, 0 ] },
	{ tc: upperUnit1normK1, norm: 'one-norm', uplo: 'upper', diag: 'unit', N: 3, KD: 1, band: [ 0, 0, 99, 99, 1, 1, 99, 99, 1, -1, 99, 99 ] },
	{ tc: lowerUnitInormK1, norm: 'inf-norm', uplo: 'lower', diag: 'unit', N: 3, KD: 1, band: [ 99, 99, 0.5, 0.5, 99, 99, 0.5, -0.5, 99, 99, 0, 0 ] },
	{ tc: nZero, norm: 'one-norm', uplo: 'upper', diag: 'non-unit', N: 0, KD: 0, band: [] },
	{ tc: identityK0, norm: 'one-norm', uplo: 'upper', diag: 'non-unit', N: 3, KD: 0, band: [ 1, 0, 1, 0, 1, 0 ] },
	{ tc: upperNonunitK11norm, norm: 'one-norm', uplo: 'upper', diag: 'non-unit', N: 4, KD: 1, band: [ 0, 0, 2, 1, 1, 0, 3, -1, 0.5, 1, 1, 2, 1, -1, 4, 0 ] },
	{ tc: upperNonunitK1Inorm, norm: 'inf-norm', uplo: 'upper', diag: 'non-unit', N: 4, KD: 1, band: [ 0, 0, 2, 1, 1, 0, 3, -1, 0.5, 1, 1, 2, 1, -1, 4, 0 ] },
	{ tc: lowerNonunitK11norm, norm: 'one-norm', uplo: 'lower', diag: 'non-unit', N: 5, KD: 1, band: [ 2, 1, 1, 1, 3, 0, 0.5, -1, 4, 1, 1, 0, 2, -1, 0.5, 1, 5, 0, 0, 0 ] },
	{ tc: lowerNonunitK1Inorm, norm: 'inf-norm', uplo: 'lower', diag: 'non-unit', N: 5, KD: 1, band: [ 2, 1, 1, 1, 3, 0, 0.5, -1, 4, 1, 1, 0, 2, -1, 0.5, 1, 5, 0, 0, 0 ] }
];

test( 'ztbcon: matches every Fortran reference fixture case', function t() {
	let rcond;
	let info;
	let c;
	let i;
	for ( i = 0; i < FORTRAN_CASES.length; i++ ) {
		c = FORTRAN_CASES[ i ];
		rcond = new Float64Array( 1 );
		info = ztbcon( c.norm, c.uplo, c.diag, c.N, c.KD, new Complex128Array( new Float64Array( c.band ) ), 1, c.KD + 1, 0, rcond, new Complex128Array( 2 * c.N ), 1, 0, new Float64Array( c.N ), 1, 0 );
		assert.strictEqual( info, c.tc.info, c.tc.name + ': info' );
		assert.ok( close( rcond[ 0 ], c.tc.rcond, 1e-14 ), c.tc.name + ': rcond ' + rcond[ 0 ] + ' vs ' + c.tc.rcond );
	}
});
