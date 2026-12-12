/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsptrf from './../../zsptrf/lib/strided.js';
import zspcon from './../lib/strided.js';
import upper_well_cond from './fixtures/upper_well_cond.json' with { type: 'json' };
import lower_well_cond from './fixtures/lower_well_cond.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one_upper from './fixtures/n_one_upper.json' with { type: 'json' };
import n_one_lower from './fixtures/n_one_lower.json' with { type: 'json' };
import identity_upper from './fixtures/identity_upper.json' with { type: 'json' };
import identity_lower from './fixtures/identity_lower.json' with { type: 'json' };
import ill_cond_upper from './fixtures/ill_cond_upper.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import fx_4x4_upper from './fixtures/4x4_upper.json' with { type: 'json' };
import fx_4x4_lower from './fixtures/4x4_lower.json' with { type: 'json' };
import imag_diag_upper from './fixtures/imag_diag_upper.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// 1-norm of a complex symmetric matrix in upper packed storage (Complex128Array).
function packedNorm1SymUpper( AP, N ) {
	const v = reinterpret( AP, 0 );
	let maxs = 0.0;
	let s, i, j, k;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i <= j; i++ ) {
			k = ( ( ( j * ( j + 1 ) ) / 2 ) + i ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		for ( i = j + 1; i < N; i++ ) {
			k = ( ( ( i * ( i + 1 ) ) / 2 ) + j ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}

// 1-norm of a complex symmetric matrix in lower packed storage.
function packedNorm1SymLower( AP, N ) {
	const v = reinterpret( AP, 0 );
	let maxs = 0.0;
	let s, i, j, k;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < j; i++ ) {
			k = lp( j, i ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		for ( i = j; i < N; i++ ) {
			k = lp( i, j ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zspcon, 'function', 'main export is a function' );
});

test( 'zspcon: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zspcon( 'invalid', 2, new Complex128Array( 3 ), 1, 0, new Int32Array( 2 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 4 ), 1, 0 );
	}, TypeError );
});

test( 'zspcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zspcon( 'upper', -1, new Complex128Array( 3 ), 1, 0, new Int32Array( 2 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 4 ), 1, 0 );
	}, RangeError );
});

test( 'zspcon: N=0 quick return', function t() {
	const tc = n_zero;
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zspcon( 'upper', 0, new Complex128Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Complex128Array( 0 ), 1, 0 );
	assert.strictEqual( info, tc.info );
	assert.strictEqual( rcond[ 0 ], tc.rcond );
});

test( 'zspcon: reference fixtures (factored AP, IPIV from Fortran ZSPTRF)', function t() {
	const cases = [
		[ 'upper', upper_well_cond ],
		[ 'lower', lower_well_cond ],
		[ 'upper', n_one_upper ],
		[ 'lower', n_one_lower ],
		[ 'upper', identity_upper ],
		[ 'lower', identity_lower ],
		[ 'upper', ill_cond_upper ],
		[ 'upper', singular_upper ],
		[ 'upper', fx_4x4_upper ],
		[ 'lower', fx_4x4_lower ],
		[ 'upper', imag_diag_upper ]
	];
	let rcond, info, IPIV, uplo, tc, AP, N, i, k;
	for ( i = 0; i < cases.length; i++ ) {
		uplo = cases[ i ][ 0 ];
		tc = cases[ i ][ 1 ];
		N = tc.ipiv.length;
		AP = new Complex128Array( tc.AP_factored );
		IPIV = new Int32Array( N );
		for ( k = 0; k < N; k++ ) {
			// Fortran 1-based pivots (negative: 2x2 block) to 0-based (~p):
			IPIV[ k ] = ( tc.ipiv[ k ] > 0 ) ? tc.ipiv[ k ] - 1 : tc.ipiv[ k ];
		}
		rcond = new Float64Array( 1 );
		info = zspcon( uplo, N, AP, 1, 0, IPIV, 1, 0, tc.anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
		assert.strictEqual( info, tc.info, tc.name + ': info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-12 ), tc.name + ': rcond expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
	}
});

test( 'zspcon: anorm=0 returns rcond=0 (upper)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 0.0, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'zspcon: identity 3x3 upper (rcond=1)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ ( ( ( i * ( i + 1 ) ) / 2 ) + i ) * 2 ] = 1.0;
	}
	const anorm = packedNorm1SymUpper( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'zspcon: identity 4x4 lower (rcond=1)', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	let i;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( i = 0; i < N; i++ ) {
		v[ lp( i, i ) * 2 ] = 1.0;
	}
	const anorm = packedNorm1SymLower( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'zspcon: real diagonal 4x4 upper', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ ( ( ( i * ( i + 1 ) ) / 2 ) + i ) * 2 ] = diag[ i ];
	}
	const anorm = packedNorm1SymUpper( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'zspcon: real diagonal 4x4 lower', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( i = 0; i < N; i++ ) {
		v[ lp( i, i ) * 2 ] = diag[ i ];
	}
	const anorm = packedNorm1SymLower( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'zspcon: complex symmetric 3x3 upper', function t() {
	// Symmetric (NOT Hermitian): A^T = A. Use complex entries.
	// A = [[2+i, 1, 0], [1, 3-i, 1+i], [0, 1+i, 4]]
	const N = 3;
	const AP = new Complex128Array( new Float64Array([
		2, 1,
		1, 0,
		3, -1,
		0, 0,
		1, 1,
		4, 0
	]) );
	const anorm = packedNorm1SymUpper( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'zspcon: complex symmetric 4x4 lower', function t() {
	// Diagonally dominant complex symmetric.
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	v[ lp( 0, 0 ) * 2 ] = 10.0;
	v[ ( lp( 1, 0 ) * 2 ) + 1 ] = 0.5;
	v[ lp( 1, 1 ) * 2 ] = 8.0;
	v[ lp( 2, 1 ) * 2 ] = 0.5;
	v[ lp( 2, 2 ) * 2 ] = 6.0;
	v[ ( lp( 3, 2 ) * 2 ) + 1 ] = 0.5;
	v[ lp( 3, 3 ) * 2 ] = 5.0;
	const anorm = packedNorm1SymLower( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'lower', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'zspcon: 4x4 indefinite upper (forces 2x2 pivots)', function t() {
	// Off-diagonal heavy (real) symmetric matrix that triggers 2x2 pivots.
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	v[ 1 * 2 ] = 1.0;
	v[ 8 * 2 ] = 1.0;
	const anorm = packedNorm1SymUpper( AP, N );
	const IPIV = new Int32Array( N );
	zsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 );
});

test( 'zspcon: singular matrix - zero diagonal in factored D (upper)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 1.0, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'zspcon: singular matrix - zero diagonal in factored D (lower)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zspcon( 'lower', N, AP, 1, 0, IPIV, 1, 0, 1.0, rcond, new Complex128Array( 2 * N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'zspcon: N=1 simple', function t() {
	const N = 1;
	const AP = new Complex128Array( 1 );
	const v = reinterpret( AP, 0 );
	v[ 0 ] = 5.0;
	const IPIV = new Int32Array( 1 );
	zsptrf( 'upper', N, AP, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zspcon( 'upper', N, AP, 1, 0, IPIV, 1, 0, 5.0, rcond, new Complex128Array( 2 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-12 ) );
});

test( 'strided: inv(D) = 0 leaves rcond = 0 (AINVNM = 0 guard)', function t() {
	// N = 1, 1x1 pivot D = Inf (nonzero, so not flagged singular): the solve
	// gives 1/Inf = 0, so the estimator returns AINVNM = 0. The reference then
	// skips RCOND = (1/AINVNM)/ANORM and returns RCOND = 0, INFO = 0.
	[ 'upper', 'lower' ].forEach( function check( uplo ) {
		const rcond = new Float64Array( [ -1.0 ] );
		const A = new Complex128Array( [ Infinity, 0.0 ] );
		const info = zspcon( uplo, 1, A, 1, 0, new Int32Array( [ 0 ] ), 1, 0, 1.0, rcond, new Complex128Array( 2 ), 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( info, 0, uplo + ': info' );
		assert.ok( Object.is( rcond[ 0 ], 0.0 ), uplo + ': rcond is exactly 0, got ' + rcond[ 0 ] );
	});
});
