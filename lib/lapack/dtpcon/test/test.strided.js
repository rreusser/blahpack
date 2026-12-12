/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtpcon from './../lib/strided.js';
import upper_nonunit_onenorm from './fixtures/upper_nonunit_onenorm.json' with { type: 'json' };
import upper_nonunit_infnorm from './fixtures/upper_nonunit_infnorm.json' with { type: 'json' };
import upper_unit_onenorm from './fixtures/upper_unit_onenorm.json' with { type: 'json' };
import upper_unit_infnorm from './fixtures/upper_unit_infnorm.json' with { type: 'json' };
import lower_nonunit_onenorm from './fixtures/lower_nonunit_onenorm.json' with { type: 'json' };
import lower_nonunit_infnorm from './fixtures/lower_nonunit_infnorm.json' with { type: 'json' };
import lower_unit_onenorm from './fixtures/lower_unit_onenorm.json' with { type: 'json' };
import lower_unit_infnorm from './fixtures/lower_unit_infnorm.json' with { type: 'json' };
import edge_n0 from './fixtures/edge_n0.json' with { type: 'json' };
import edge_n1 from './fixtures/edge_n1.json' with { type: 'json' };
import ill_conditioned_onenorm from './fixtures/ill_conditioned_onenorm.json' with { type: 'json' };
import ill_conditioned_infnorm from './fixtures/ill_conditioned_infnorm.json' with { type: 'json' };
import identity_onenorm from './fixtures/identity_onenorm.json' with { type: 'json' };
import identity_infnorm from './fixtures/identity_infnorm.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// Pack an N-by-N upper triangular column-major matrix into AP
// AP[i + j*(j+1)/2] = A[i,j] for 0 <= i <= j < N
function packUpper( A, N ) {
	const AP = new Float64Array( N * (N+1) / 2 );
	let j, i;
	let k = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			AP[ k ] = A[ i + j*N ];
			k++;
		}
	}
	return AP;
}

// Pack an N-by-N lower triangular column-major matrix into AP
// AP[(j*(2*N-j+1))/2 + (i-j)] = A[i,j] for 0 <= j <= i < N
function packLower( A, N ) {
	const AP = new Float64Array( N * (N+1) / 2 );
	let j, i;
	let k = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			AP[ k ] = A[ i + j*N ];
			k++;
		}
	}
	return AP;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dtpcon, 'function', 'main export is a function' );
});

test( 'dtpcon: throws TypeError for invalid uplo', function t() {
	const AP = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtpcon( 'one-norm', 'invalid', 'non-unit', 2, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtpcon: throws TypeError for invalid diag', function t() {
	const AP = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtpcon( 'one-norm', 'upper', 'invalid', 2, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtpcon: throws RangeError for negative N', function t() {
	const AP = new Float64Array( 3 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtpcon( 'one-norm', 'upper', 'non-unit', -1, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, RangeError );
});

test( 'dtpcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', 0, new Float64Array( 0 ), 1, 0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'dtpcon: zero matrix returns rcond=0', function t() {
	const N = 3;
	const AP = new Float64Array( 6 );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dtpcon: identity 3x3 upper non-unit (one-norm, rcond=1)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtpcon: identity 3x3 upper non-unit (inf-norm, rcond=1)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtpcon: upper unit 4x4 (one-norm)', function t() {
	// Unit-diagonal (off-diags small) ⇒ rcond near 1
	const N = 4;
	const A = new Float64Array( N*N );

	// Set strict upper part and 1's on diagonal explicitly (diag is implicit unit, but pack still expects something there)
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: upper unit 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'upper', 'unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: lower non-unit 4x4 diagonal (one-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0;
	A[ 5 ] = 3.0;
	A[ 10 ] = 2.0;
	A[ 15 ] = 1.0;
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'lower', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );

	// diag-only triangular ⇒ rcond = min/max = 1/4
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtpcon: lower non-unit 4x4 diagonal (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0;
	A[ 5 ] = 3.0;
	A[ 10 ] = 2.0;
	A[ 15 ] = 1.0;
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'lower', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtpcon: lower unit 4x4 (one-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'lower', 'unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: lower unit 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'lower', 'unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: ill-conditioned upper 4x4 (small rcond)', function t() {
	// Diagonal with [1, 1e-6, 1, 1] is ill-conditioned
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0;
	A[ 5 ] = 1e-6;
	A[ 10 ] = 1.0;
	A[ 15 ] = 1.0;
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] < 1e-5 );
});

test( 'dtpcon: well-conditioned upper non-unit 3x3 (one-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );

	// Upper-triangular with diag 2,2,2 and superdiag entries 1
	A[ 0 ] = 2.0;
	A[ 3 ] = 1.0; A[ 4 ] = 2.0;
	A[ 6 ] = 0.0; A[ 7 ] = 1.0; A[ 8 ] = 2.0;
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: well-conditioned upper non-unit 3x3 (inf-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0;
	A[ 3 ] = 1.0; A[ 4 ] = 2.0;
	A[ 6 ] = 0.0; A[ 7 ] = 1.0; A[ 8 ] = 2.0;
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: lower non-unit 3x3 well-conditioned (one-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0; A[ 1 ] = 1.0; A[ 2 ] = 0.0;
	A[ 4 ] = 2.0; A[ 5 ] = 1.0;
	A[ 8 ] = 2.0;
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'lower', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: lower non-unit 3x3 well-conditioned (inf-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0; A[ 1 ] = 1.0; A[ 2 ] = 0.0;
	A[ 4 ] = 2.0; A[ 5 ] = 1.0;
	A[ 8 ] = 2.0;
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'lower', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtpcon: 6x6 upper non-unit dense triangle exercises reverse-comm loop', function t() {
	const N = 6;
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
	const AP = packUpper( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dtpcon: 6x6 lower non-unit dense triangle (inf-norm)', function t() {
	const N = 6;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			if ( i === j ) {
				A[ i + j*N ] = 5.0;
			} else {
				A[ i + j*N ] = ( ((i*3) + (j*7)) % 5 ) - 2;
			}
		}
	}
	const AP = packLower( A, N );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'inf-norm', 'lower', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dtpcon: N=1 upper non-unit', function t() {
	const N = 1;
	const AP = new Float64Array( [ 2.0 ] );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtpcon( 'one-norm', 'upper', 'non-unit', N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});


// FIXTURE CASES (test/fortran/test_dtpcon.f90) //

const UPPER_AP = [ 10.0, -1.0, 8.0, 2.0, -2.0, 12.0, -1.0, 1.0, -3.0, 6.0 ];
const LOWER_AP = [ 5.0, -2.0, 1.0, -1.0, 7.0, -1.0, 2.0, 9.0, -3.0, 11.0 ];
const ILL_AP = [ 1.0e12, 0.0, 1.0, 0.0, 0.0, 1.0e-12 ];
const IDENTITY_AP = [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ];
const FIXTURE_CASES = [
	[ upper_nonunit_onenorm, 'one-norm', 'upper', 'non-unit', 4, UPPER_AP ],
	[ upper_nonunit_infnorm, 'inf-norm', 'upper', 'non-unit', 4, UPPER_AP ],
	[ upper_unit_onenorm, 'one-norm', 'upper', 'unit', 4, UPPER_AP ],
	[ upper_unit_infnorm, 'inf-norm', 'upper', 'unit', 4, UPPER_AP ],
	[ lower_nonunit_onenorm, 'one-norm', 'lower', 'non-unit', 4, LOWER_AP ],
	[ lower_nonunit_infnorm, 'inf-norm', 'lower', 'non-unit', 4, LOWER_AP ],
	[ lower_unit_onenorm, 'one-norm', 'lower', 'unit', 4, LOWER_AP ],
	[ lower_unit_infnorm, 'inf-norm', 'lower', 'unit', 4, LOWER_AP ],
	[ edge_n0, 'one-norm', 'upper', 'non-unit', 0, [] ],
	[ edge_n1, 'one-norm', 'upper', 'non-unit', 1, [ 3.0 ] ],
	[ ill_conditioned_onenorm, 'one-norm', 'upper', 'non-unit', 3, ILL_AP ],
	[ ill_conditioned_infnorm, 'inf-norm', 'upper', 'non-unit', 3, ILL_AP ],
	[ identity_onenorm, 'one-norm', 'upper', 'non-unit', 3, IDENTITY_AP ],
	[ identity_infnorm, 'inf-norm', 'upper', 'non-unit', 3, IDENTITY_AP ]
];

FIXTURE_CASES.forEach( function each( c ) {
	const tc = c[ 0 ];
	test( 'dtpcon: fixture ' + tc.name, function t() {
		const N = c[ 4 ];
		const AP = new Float64Array( c[ 5 ] );
		const rcond = new Float64Array( 1 );
		const work = new Float64Array( Math.max( 1, 3 * N ) );
		const iwork = new Int32Array( Math.max( 1, N ) );
		const info = dtpcon( c[ 1 ], c[ 2 ], c[ 3 ], N, AP, 1, 0, rcond, work, 1, 0, iwork, 1, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
	});
});
