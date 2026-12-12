/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtbcon from './../lib/strided.js';
import upperUnitOnenorm from './fixtures/upper_unit_onenorm.json' with { type: 'json' };
import upperUnitInfnorm from './fixtures/upper_unit_infnorm.json' with { type: 'json' };
import lowerNonunitOnenorm from './fixtures/lower_nonunit_onenorm.json' with { type: 'json' };
import lowerNonunitInfnorm from './fixtures/lower_nonunit_infnorm.json' with { type: 'json' };
import lowerUnitOnenorm from './fixtures/lower_unit_onenorm.json' with { type: 'json' };
import lowerUnitInfnorm from './fixtures/lower_unit_infnorm.json' with { type: 'json' };
import edgeN0 from './fixtures/edge_n0.json' with { type: 'json' };
import edgeN1Kd0 from './fixtures/edge_n1_kd0.json' with { type: 'json' };
import identityOnenorm from './fixtures/identity_onenorm.json' with { type: 'json' };
import identityInfnorm from './fixtures/identity_infnorm.json' with { type: 'json' };
import illConditionedOnenorm from './fixtures/ill_conditioned_onenorm.json' with { type: 'json' };
import illConditionedInfnorm from './fixtures/ill_conditioned_infnorm.json' with { type: 'json' };
import upperNonunitOnenormKd3 from './fixtures/upper_nonunit_onenorm_kd3.json' with { type: 'json' };
import upperNonunitInfnormKd3 from './fixtures/upper_nonunit_infnorm_kd3.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// Build an upper-triangular band matrix in band storage from full N-by-N column-major matrix.
// LDAB = KD+1. AB[KD + i - j, j] = A[i,j] for max(0,j-KD) <= i <= j.
function packUpperBand( A, N, KD ) {
	const LDAB = KD + 1;
	const AB = new Float64Array( LDAB * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		const ilo = Math.max( 0, j - KD );
		for ( i = ilo; i <= j; i++ ) {
			AB[ KD + i - j + j*LDAB ] = A[ i + j*N ];
		}
	}
	return AB;
}

// Build a lower-triangular band matrix in band storage from full N-by-N column-major matrix.
// LDAB = KD+1. AB[i - j, j] = A[i,j] for j <= i <= min(N-1, j+KD).
function packLowerBand( A, N, KD ) {
	const LDAB = KD + 1;
	const AB = new Float64Array( LDAB * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		const ihi = Math.min( N-1, j + KD );
		for ( i = j; i <= ihi; i++ ) {
			AB[ i - j + j*LDAB ] = A[ i + j*N ];
		}
	}
	return AB;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dtbcon, 'function', 'main export is a function' );
});

test( 'dtbcon: throws TypeError for invalid uplo', function t() {
	const AB = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtbcon( 'one-norm', 'invalid', 'non-unit', 2, 0, AB, 1, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtbcon: throws TypeError for invalid diag', function t() {
	const AB = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtbcon( 'one-norm', 'upper', 'invalid', 2, 0, AB, 1, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtbcon: throws RangeError for negative N', function t() {
	const AB = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtbcon( 'one-norm', 'upper', 'non-unit', -1, 0, AB, 1, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, RangeError );
});

test( 'dtbcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', 0, 0, new Float64Array( 0 ), 1, 1, 0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'dtbcon: zero matrix returns rcond=0', function t() {
	const N = 3;
	const KD = 0;
	const AB = new Float64Array( (KD+1)*N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dtbcon: identity 3x3 KD=0 upper non-unit (one-norm)', function t() {
	const N = 3;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtbcon: identity 3x3 KD=0 upper non-unit (inf-norm)', function t() {
	const N = 3;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtbcon: upper unit KD=1 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: upper unit KD=1 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'upper', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: lower non-unit diagonal KD=0 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtbcon: lower non-unit diagonal KD=0 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtbcon: lower unit KD=1 4x4 (one-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'lower', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: lower unit KD=1 4x4 (inf-norm)', function t() {
	const N = 4;
	const KD = 1;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'lower', 'unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: ill-conditioned KD=0 (small rcond)', function t() {
	// Diag [1, 1e-6, 1, 1] ill-conditioned
	const N = 4;
	const KD = 0;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 5 ] = 1e-6; A[ 10 ] = 1.0; A[ 15 ] = 1.0;
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] < 1e-5 );
});

test( 'dtbcon: well-conditioned upper KD=2 5x5 (one-norm)', function t() {
	const N = 5;
	const KD = 2;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else if ( j - i === 1 ) {
				A[ i + j*N ] = 1.0;
			} else if ( j - i === 2 ) {
				A[ i + j*N ] = 0.5;
			}
		}
	}
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: well-conditioned upper KD=2 5x5 (inf-norm)', function t() {
	const N = 5;
	const KD = 2;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max(0, j-KD); i <= j; i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else if ( j - i === 1 ) {
				A[ i + j*N ] = 1.0;
			} else if ( j - i === 2 ) {
				A[ i + j*N ] = 0.5;
			}
		}
	}
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: well-conditioned lower KD=2 5x5 (one-norm)', function t() {
	const N = 5;
	const KD = 2;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else if ( i - j === 1 ) {
				A[ i + j*N ] = 1.0;
			} else if ( i - j === 2 ) {
				A[ i + j*N ] = 0.5;
			}
		}
	}
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: well-conditioned lower KD=2 5x5 (inf-norm)', function t() {
	const N = 5;
	const KD = 2;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min(N-1, j+KD); i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else if ( i - j === 1 ) {
				A[ i + j*N ] = 1.0;
			} else if ( i - j === 2 ) {
				A[ i + j*N ] = 0.5;
			}
		}
	}
	const AB = packLowerBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'inf-norm', 'lower', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtbcon: 6x6 dense upper KD=5 exercises full reverse-comm loop', function t() {
	const N = 6;
	const KD = 5;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else {
				A[ i + j*N ] = ( ((i*3) + (j*7)) % 5 ) - 2;
			}
		}
	}
	const AB = packUpperBand( A, N, KD );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dtbcon: N=1 KD=0 upper non-unit', function t() {
	const N = 1;
	const KD = 0;
	const AB = new Float64Array( [ 2.0 ] );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtbcon( 'one-norm', 'upper', 'non-unit', N, KD, AB, 1, KD+1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});


// FIXTURE CASES //

// Band matrices from test/fortran/test_dtbcon.f90, stored column-major with LDAB = 5 (as in the Fortran program). Each entry lists the nonzero band entries as [ row, col, value ] (0-based).
const UPPER_KD2 = [ [ 2, 0, 10.0 ], [ 1, 1, -1.0 ], [ 2, 1, 8.0 ], [ 0, 2, 2.0 ], [ 1, 2, -2.0 ], [ 2, 2, 12.0 ], [ 0, 3, 1.0 ], [ 1, 3, -3.0 ], [ 2, 3, 6.0 ] ];
const LOWER_KD2 = [ [ 0, 0, 5.0 ], [ 1, 0, -2.0 ], [ 2, 0, 1.0 ], [ 0, 1, 7.0 ], [ 1, 1, -1.0 ], [ 2, 1, 2.0 ], [ 0, 2, 9.0 ], [ 1, 2, -3.0 ], [ 0, 3, 11.0 ] ];
const N1_KD0 = [ [ 0, 0, 3.0 ] ];
const IDENTITY_KD1 = [ [ 1, 0, 1.0 ], [ 1, 1, 1.0 ], [ 1, 2, 1.0 ] ];
const ILL_KD0 = [ [ 0, 0, 1.0e12 ], [ 0, 1, 1.0 ], [ 0, 2, 1.0e-12 ] ];
const UPPER_KD3 = [ [ 3, 0, 4.0 ], [ 2, 1, -1.0 ], [ 3, 1, 6.0 ], [ 1, 2, 2.0 ], [ 2, 2, -2.0 ], [ 3, 2, 8.0 ], [ 0, 3, -1.0 ], [ 1, 3, 1.0 ], [ 2, 3, -3.0 ], [ 3, 3, 5.0 ], [ 1, 4, 2.0 ], [ 2, 4, -2.0 ], [ 3, 4, 7.0 ] ];

const CASES = [
	[ upperUnitOnenorm, 'one-norm', 'upper', 'unit', 4, 2, UPPER_KD2 ],
	[ upperUnitInfnorm, 'inf-norm', 'upper', 'unit', 4, 2, UPPER_KD2 ],
	[ lowerNonunitOnenorm, 'one-norm', 'lower', 'non-unit', 4, 2, LOWER_KD2 ],
	[ lowerNonunitInfnorm, 'inf-norm', 'lower', 'non-unit', 4, 2, LOWER_KD2 ],
	[ lowerUnitOnenorm, 'one-norm', 'lower', 'unit', 4, 2, LOWER_KD2 ],
	[ lowerUnitInfnorm, 'inf-norm', 'lower', 'unit', 4, 2, LOWER_KD2 ],
	[ edgeN0, 'one-norm', 'upper', 'non-unit', 0, 0, [] ],
	[ edgeN1Kd0, 'one-norm', 'upper', 'non-unit', 1, 0, N1_KD0 ],
	[ identityOnenorm, 'one-norm', 'upper', 'non-unit', 3, 1, IDENTITY_KD1 ],
	[ identityInfnorm, 'inf-norm', 'upper', 'non-unit', 3, 1, IDENTITY_KD1 ],
	[ illConditionedOnenorm, 'one-norm', 'upper', 'non-unit', 3, 0, ILL_KD0 ],
	[ illConditionedInfnorm, 'inf-norm', 'upper', 'non-unit', 3, 0, ILL_KD0 ],
	[ upperNonunitOnenormKd3, 'one-norm', 'upper', 'non-unit', 5, 3, UPPER_KD3 ],
	[ upperNonunitInfnormKd3, 'inf-norm', 'upper', 'non-unit', 5, 3, UPPER_KD3 ]
];

CASES.forEach( function each( c ) {
	const tc = c[ 0 ];
	test( 'dtbcon: fixture ' + tc.name, function t() {
		const LDAB = 5;
		const N = c[ 4 ];
		const AB = new Float64Array( LDAB * 6 );
		const rcond = new Float64Array( 1 );
		const work = new Float64Array( 18 );
		const iwork = new Int32Array( 6 );
		let k;
		for ( k = 0; k < c[ 6 ].length; k++ ) {
			AB[ c[ 6 ][ k ][ 0 ] + ( c[ 6 ][ k ][ 1 ] * LDAB ) ] = c[ 6 ][ k ][ 2 ];
		}
		const info = dtbcon( c[ 1 ], c[ 2 ], c[ 3 ], N, c[ 5 ], AB, 1, LDAB, 0, rcond, work, 1, 0, iwork, 1, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond matches fixture: ' + rcond[ 0 ] + ' vs ' + tc.rcond );
	});
});
