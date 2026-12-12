/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsptrf from './../../dsptrf/lib/strided.js';
import dspcon from './../lib/strided.js';
import upper_well_cond from './fixtures/upper_well_cond.json' with { type: 'json' };
import lower_well_cond from './fixtures/lower_well_cond.json' with { type: 'json' };
import identity_upper from './fixtures/identity_upper.json' with { type: 'json' };
import identity_lower from './fixtures/identity_lower.json' with { type: 'json' };
import ill_cond_upper from './fixtures/ill_cond_upper.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import upper_4x4 from './fixtures/4x4_upper.json' with { type: 'json' };
import lower_4x4 from './fixtures/4x4_lower.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// 1-norm of a symmetric N-by-N matrix in upper packed storage.
function packedNorm1Upper( AP, N ) {
	let maxs = 0.0;
	let s, i, j, p;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i <= j; i++ ) {
			p = ( ( j * ( j + 1 ) ) / 2 ) + i;
			s += Math.abs( AP[ p ] );
		}
		for ( i = j + 1; i < N; i++ ) {
			p = ( ( i * ( i + 1 ) ) / 2 ) + j;
			s += Math.abs( AP[ p ] );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}

// 1-norm of a symmetric N-by-N matrix in lower packed storage.
function packedNorm1Lower( AP, N ) {
	let maxs = 0.0;
	let s, i, j, p;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < j; i++ ) {
			p = lp( j, i );
			s += Math.abs( AP[ p ] );
		}
		for ( i = j; i < N; i++ ) {
			p = lp( i, j );
			s += Math.abs( AP[ p ] );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dspcon, 'function', 'main export is a function' );
});

test( 'dspcon: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dspcon( 'invalid', 2, new Float64Array( 3 ), 1, 0, new Int32Array( 2 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 4 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dspcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dspcon( 'upper', -1, new Float64Array( 3 ), 1, 0, new Int32Array( 2 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 4 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dspcon: N=0 quick return', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dspcon( 'upper', 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 1.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'dspcon: anorm=0 returns rcond=0 (upper)', function t() {
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 0.0, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dspcon: identity 3x3 upper (rcond=1)', function t() {
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( ( i * ( i + 1 ) ) / 2 ) + i ] = 1.0;
	}
	const anorm = packedNorm1Upper( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dspcon: identity 4x4 lower (rcond=1)', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( i * ( ( 2 * N ) - i + 1 ) ) / 2 ] = 1.0;
	}
	const anorm = packedNorm1Lower( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dspcon: diagonal 4x4 upper', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( ( i * ( i + 1 ) ) / 2 ) + i ] = diag[ i ];
	}
	const anorm = packedNorm1Upper( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dspcon: diagonal 4x4 lower', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( i * ( ( 2 * N ) - i + 1 ) ) / 2 ] = diag[ i ];
	}
	const anorm = packedNorm1Lower( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dspcon: indefinite tridiag 3x3 upper', function t() {
	// A = [[2,1,0],[1,-3,1],[0,1,2]] symmetric indefinite
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	AP[ 0 ] = 2.0;
	AP[ 1 ] = 1.0;
	AP[ 2 ] = -3.0;
	AP[ 3 ] = 0.0;
	AP[ 4 ] = 1.0;
	AP[ 5 ] = 2.0;
	const anorm = packedNorm1Upper( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'dspcon: 4x4 SPD lower', function t() {
	// A = [[4,1,0,0],[1,4,1,0],[0,1,4,1],[0,0,1,4]] in lower packed.
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	AP[ lp( 0, 0 ) ] = 4.0;
	AP[ lp( 1, 0 ) ] = 1.0;
	AP[ lp( 1, 1 ) ] = 4.0;
	AP[ lp( 2, 1 ) ] = 1.0;
	AP[ lp( 2, 2 ) ] = 4.0;
	AP[ lp( 3, 2 ) ] = 1.0;
	AP[ lp( 3, 3 ) ] = 4.0;
	const anorm = packedNorm1Lower( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'dspcon: 4x4 indefinite upper (forces 2x2 pivots)', function t() {
	// Off-diagonal-heavy matrix that triggers 2x2 Bunch-Kaufman pivots.
	// A = [[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]] is symmetric, has
	// 2x2 pivots in dsptrf.
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );

	// Upper packed: (0,0)=0,(0,1)=1,(1,1)=0,(0,2)=0,(1,2)=0,(2,2)=0,(0,3)=0,(1,3)=0,(2,3)=1,(3,3)=0
	AP[ 1 ] = 1.0;
	AP[ 8 ] = 1.0;
	const anorm = packedNorm1Upper( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dspcon: 4x4 indefinite lower (forces 2x2 pivots)', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	AP[ lp( 1, 0 ) ] = 1.0;
	AP[ lp( 3, 2 ) ] = 1.0;
	const anorm = packedNorm1Lower( AP, N );
	const IPIV = new Int32Array( N );
	dsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'dspcon: singular matrix - zero diagonal in factored D (upper)', function t() {
	// Construct factored AP/IPIV with zero diagonal and 1x1 pivots so
	// dspcon's nonsingular check kicks in and returns rcond=0.
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );

	// Zero matrix, 1x1 pivots IPIV[k]=k mean A is treated as already factored

	// With D = 0 on the diagonal, so it's reported singular.
	const IPIV = new Int32Array( N ); // All zeros >= 0 means 1x1 pivots (kp=0 for all).
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 1.0, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dspcon: singular matrix - zero diagonal in factored D (lower)', function t() {
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, 1.0, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'dspcon: N=1 simple', function t() {
	const N = 1;
	const AP = new Float64Array( 1 );
	AP[ 0 ] = 5.0;
	const IPIV = new Int32Array( 1 );
	dsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 5.0, rcond, new Float64Array( 2 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-12 ) );
});

test( 'strided: inv(D) = 0 leaves rcond = 0 (AINVNM = 0 guard)', function t() {
	// N = 1, 1x1 pivot D = Inf (nonzero, so not flagged singular): the solve
	// gives 1/Inf = 0, so the estimator returns AINVNM = 0. The reference then
	// skips RCOND = (1/AINVNM)/ANORM and returns RCOND = 0, INFO = 0.
	[ 'upper', 'lower' ].forEach( function check( uplo ) {
		const rcond = new Float64Array( [ -1.0 ] );
		const A = new Float64Array( [ Infinity ] );
		const info = dspcon( uplo, 1, A, 1, 0, new Int32Array( [ 0 ] ), 1, 0, 1.0, rcond, new Float64Array( 2 ), 1, 0, new Int32Array( 1 ), 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( info, 0, uplo + ': info' );
		assert.ok( Object.is( rcond[ 0 ], 0.0 ), uplo + ': rcond is exactly 0, got ' + rcond[ 0 ] );
	});
});


// FIXTURE CASES (test/fortran/test_dspcon.f90) //

const FIXTURE_CASES = [
	{
		'fixture': upper_well_cond,
		'uplo': 'upper',
		'N': 3,
		'AP': [ 4.0, 1.0, 3.0, 1.0, 1.0, 2.0 ]
	},
	{
		'fixture': lower_well_cond,
		'uplo': 'lower',
		'N': 3,
		'AP': [ 4.0, 1.0, 1.0, 3.0, 1.0, 2.0 ]
	},
	{
		'fixture': identity_upper,
		'uplo': 'upper',
		'N': 3,
		'AP': [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ]
	},
	{
		'fixture': identity_lower,
		'uplo': 'lower',
		'N': 3,
		'AP': [ 1.0, 0.0, 0.0, 1.0, 0.0, 1.0 ]
	},
	{
		'fixture': ill_cond_upper,
		'uplo': 'upper',
		'N': 3,
		'AP': [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0e-15 ]
	},
	{
		'fixture': singular_upper,
		'uplo': 'upper',
		'N': 3,
		'AP': [ 1.0, 2.0, 4.0, 3.0, 6.0, 9.0 ]
	},
	{
		'fixture': n_one_upper,
		'uplo': 'upper',
		'N': 1,
		'AP': [ 5.0 ]
	},
	{
		'fixture': upper_4x4,
		'uplo': 'upper',
		'N': 4,
		'AP': [ 10.0, 1.0, 8.0, 2.0, 1.0, 6.0, 0.0, 1.0, 1.0, 5.0 ]
	},
	{
		'fixture': lower_4x4,
		'uplo': 'lower',
		'N': 4,
		'AP': [ 10.0, 1.0, 2.0, 0.0, 8.0, 1.0, 1.0, 6.0, 1.0, 5.0 ]
	}
];

FIXTURE_CASES.forEach( function each( c ) {
	const tc = c.fixture;
	test( 'dspcon: fixture ' + tc.name, function t() {
		const N = c.N;
		const AP = new Float64Array( c.AP );
		const IPIV = new Int32Array( N );
		const rcond = new Float64Array( 1 );
		let anorm;
		let info;
		let i;
		if ( c.uplo === 'upper' ) {
			anorm = packedNorm1Upper( AP, N );
		} else {
			anorm = packedNorm1Lower( AP, N );
		}
		assert.ok( close( anorm, tc.anorm, 1e-14 ), 'anorm: expected ' + tc.anorm + ', got ' + anorm );
		dsptrf( c.uplo, N, AP, 1, 0, IPIV, 1, 0 );
		info = dspcon( c.uplo, N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Float64Array( 2 * N ), 1, 0, new Int32Array( N ), 1, 0 );
		assert.strictEqual( info, tc.info, 'info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-12 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
		if ( tc.ap ) {
			for ( i = 0; i < tc.ap.length; i++ ) {
				assert.ok( close( AP[ i ], tc.ap[ i ], 1e-14 ), 'ap[' + i + ']: expected ' + tc.ap[ i ] + ', got ' + AP[ i ] );
			}
		}
		if ( tc.ipiv ) {
			for ( i = 0; i < tc.ipiv.length; i++ ) {
				// Fortran 1-based positive pivots -> 0-based; negative (2x2) -> bitwise-not of 0-based
				assert.strictEqual( IPIV[ i ], ( tc.ipiv[ i ] > 0 ) ? tc.ipiv[ i ] - 1 : ~( -tc.ipiv[ i ] - 1 ), 'ipiv[' + i + ']' );
			}
		}
	});
});

test( 'dspcon: fixture n_zero', function t() {
	const rcond = new Float64Array( [ 0.5 ] );
	const info = dspcon( 'upper', 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, n_zero.info, 'info' );
	assert.strictEqual( rcond[ 0 ], n_zero.rcond, 'rcond' );
});
