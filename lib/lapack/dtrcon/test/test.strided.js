/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dtrcon from './../lib/strided.js';

// FIXTURES //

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


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dtrcon, 'function', 'main export is a function' );
});

test( 'dtrcon: throws TypeError for invalid uplo', function t() {
	const A = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtrcon( 'one-norm', 'invalid', 'non-unit', 2, A, 1, 2, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtrcon: throws TypeError for invalid diag', function t() {
	const A = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtrcon( 'one-norm', 'upper', 'invalid', 2, A, 1, 2, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, TypeError );
});

test( 'dtrcon: throws RangeError for negative N', function t() {
	const A = new Float64Array( 4 );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 6 );
	const iwork = new Int32Array( 2 );
	assert.throws( function throws() {
		dtrcon( 'one-norm', 'upper', 'non-unit', -1, A, 1, 2, 0, rcond, work, 1, 0, iwork, 1, 0 );
	}, RangeError );
});

test( 'dtrcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', 0, new Float64Array( 0 ), 1, 1, 0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'dtrcon: zero matrix returns rcond=0', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dtrcon: identity 3x3 upper non-unit (one-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtrcon: identity 3x3 upper non-unit (inf-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dtrcon: upper unit 4x4 (one-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: upper unit 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'upper', 'unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: lower non-unit diagonal 4x4 (one-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'lower', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtrcon: lower non-unit diagonal 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 4.0; A[ 5 ] = 3.0; A[ 10 ] = 2.0; A[ 15 ] = 1.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'lower', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dtrcon: lower unit 4x4 (one-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'lower', 'unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: lower unit 4x4 (inf-norm)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			A[ i + j*N ] = ( i === j ) ? 1.0 : 0.1;
		}
	}
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'lower', 'unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: ill-conditioned upper diag (small rcond)', function t() {
	const N = 4;
	const A = new Float64Array( N*N );
	A[ 0 ] = 1.0; A[ 5 ] = 1e-6; A[ 10 ] = 1.0; A[ 15 ] = 1.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] < 1e-5 );
});

test( 'dtrcon: well-conditioned upper non-unit 3x3 (one-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0;
	A[ 3 ] = 1.0; A[ 4 ] = 2.0;
	A[ 6 ] = 0.0; A[ 7 ] = 1.0; A[ 8 ] = 2.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: well-conditioned upper non-unit 3x3 (inf-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0;
	A[ 3 ] = 1.0; A[ 4 ] = 2.0;
	A[ 6 ] = 0.0; A[ 7 ] = 1.0; A[ 8 ] = 2.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: well-conditioned lower non-unit 3x3 (one-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0; A[ 1 ] = 1.0; A[ 2 ] = 0.0;
	A[ 4 ] = 2.0; A[ 5 ] = 1.0;
	A[ 8 ] = 2.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'lower', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: well-conditioned lower non-unit 3x3 (inf-norm)', function t() {
	const N = 3;
	const A = new Float64Array( N*N );
	A[ 0 ] = 2.0; A[ 1 ] = 1.0; A[ 2 ] = 0.0;
	A[ 4 ] = 2.0; A[ 5 ] = 1.0;
	A[ 8 ] = 2.0;
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'lower', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dtrcon: 6x6 dense upper non-unit exercises reverse-comm loop (one-norm)', function t() {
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
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dtrcon: 6x6 dense lower non-unit (inf-norm)', function t() {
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
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'inf-norm', 'lower', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dtrcon: N=1 upper non-unit', function t() {
	const N = 1;
	const A = new Float64Array( [ 2.0 ] );
	const rcond = new Float64Array( 1 );
	const work = new Float64Array( 3 * N );
	const iwork = new Int32Array( N );
	const info = dtrcon( 'one-norm', 'upper', 'non-unit', N, A, 1, N, 0, rcond, work, 1, 0, iwork, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});


// FIXTURE CASES (test/fortran/test_dtrcon.f90) //

// Column-major 4x4 upper triangular matrix from the Fortran test program:
var UPPER4 = [ 10.0, 0.0, 0.0, 0.0, -1.0, 8.0, 0.0, 0.0, 2.0, -2.0, 12.0, 0.0, -1.0, 1.0, -3.0, 6.0 ];

// Column-major 4x4 lower triangular matrix from the Fortran test program:
var LOWER4 = [ 5.0, -2.0, 1.0, -1.0, 0.0, 7.0, -1.0, 2.0, 0.0, 0.0, 9.0, -3.0, 0.0, 0.0, 0.0, 11.0 ];

// Column-major 3x3 diagonal ill-conditioned matrix:
var ILL3 = [ 1.0e12, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0e-12 ];

// Column-major 3x3 identity matrix:
var EYE3 = [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ];

var CASES = [
	[ upper_nonunit_onenorm, 'one-norm', 'upper', 'non-unit', 4, UPPER4 ],
	[ upper_nonunit_infnorm, 'inf-norm', 'upper', 'non-unit', 4, UPPER4 ],
	[ upper_unit_onenorm, 'one-norm', 'upper', 'unit', 4, UPPER4 ],
	[ upper_unit_infnorm, 'inf-norm', 'upper', 'unit', 4, UPPER4 ],
	[ lower_nonunit_onenorm, 'one-norm', 'lower', 'non-unit', 4, LOWER4 ],
	[ lower_nonunit_infnorm, 'inf-norm', 'lower', 'non-unit', 4, LOWER4 ],
	[ lower_unit_onenorm, 'one-norm', 'lower', 'unit', 4, LOWER4 ],
	[ lower_unit_infnorm, 'inf-norm', 'lower', 'unit', 4, LOWER4 ],
	[ edge_n0, 'one-norm', 'upper', 'non-unit', 0, [] ],
	[ edge_n1, 'one-norm', 'upper', 'non-unit', 1, [ 3.0 ] ],
	[ ill_conditioned_onenorm, 'one-norm', 'upper', 'non-unit', 3, ILL3 ],
	[ ill_conditioned_infnorm, 'inf-norm', 'upper', 'non-unit', 3, ILL3 ],
	[ identity_onenorm, 'one-norm', 'upper', 'non-unit', 3, EYE3 ],
	[ identity_infnorm, 'inf-norm', 'upper', 'non-unit', 3, EYE3 ]
];

CASES.forEach( function each( c ) {
	var tc = c[ 0 ];
	test( 'dtrcon: fixture ' + tc.name, function t() {
		var rcond;
		var iwork;
		var work;
		var info;
		var N;
		var A;
		N = c[ 4 ];
		A = new Float64Array( c[ 5 ] );
		rcond = new Float64Array( 1 );
		work = new Float64Array( Math.max( 1, 3 * N ) );
		iwork = new Int32Array( Math.max( 1, N ) );
		info = dtrcon( c[ 1 ], c[ 2 ], c[ 3 ], N, A, 1, Math.max( 1, N ), 0, rcond, work, 1, 0, iwork, 1, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
	});
});
