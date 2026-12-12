/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpptrf from './../../dpptrf/lib/strided.js';
import dlansp from './../../dlansp/lib/strided.js';
import dppcon from './../lib/strided.js';
import identity_upper from './fixtures/identity_upper.json' with { type: 'json' };
import identity_lower from './fixtures/identity_lower.json' with { type: 'json' };
import well_cond_upper from './fixtures/well_cond_upper.json' with { type: 'json' };
import well_cond_lower from './fixtures/well_cond_lower.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import anorm_zero from './fixtures/anorm_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import fx_4x4_upper from './fixtures/4x4_upper.json' with { type: 'json' };
import fx_4x4_lower from './fixtures/4x4_lower.json' with { type: 'json' };
import ill_cond from './fixtures/ill_cond.json' with { type: 'json' };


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

		// Column j: rows i=0..j stored at AP[ j*(j+1)/2 + i ]
		for ( i = 0; i <= j; i++ ) {
			p = ( ( j * ( j + 1 ) ) / 2 ) + i;
			s += Math.abs( AP[ p ] );
		}
		// Rows i=j+1..N-1: A(i,j) == A(j,i), stored at AP[ i*(i+1)/2 + j ]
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

	// Lower-packed addressing: AP[ j*(2*N - j - 1)/2 + i ] for i >= j
	function idxLower( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( j = 0; j < N; j++ ) {
		s = 0.0;

		// Rows i < j: A(i,j) == A(j,i), stored at AP[idxLower(j,i)]
		for ( i = 0; i < j; i++ ) {
			p = idxLower( j, i );
			s += Math.abs( AP[ p ] );
		}
		for ( i = j; i < N; i++ ) {
			p = idxLower( i, j );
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
	assert.strictEqual( typeof dppcon, 'function', 'main export is a function' );
});

test( 'dppcon: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dppcon( 'invalid', 2, new Float64Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 6 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dppcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dppcon( 'upper', -1, new Float64Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Float64Array( 6 ), 1, 0, new Int32Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dppcon: N=0 quick return', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = dppcon( 'upper', 0, new Float64Array( 0 ), 1, 0, 0.0, rcond, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, n_zero.info );
	assert.strictEqual( rcond[ 0 ], n_zero.rcond );
});

test( 'dppcon: anorm=0 returns rcond=0 (upper)', function t() {
	const N = 3;
	const AP = new Float64Array( [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ] );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	dpptrf( 'upper', N, AP, 1, 0 );
	const info = dppcon( 'upper', N, AP, 1, 0, 0.0, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, anorm_zero.info );
	assert.strictEqual( rcond[ 0 ], anorm_zero.rcond );
});

test( 'dppcon: identity 3x3 upper (rcond=1)', function t() {
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( ( i * ( i + 1 ) ) / 2 ) + i ] = 1.0;
	}
	const anorm = packedNorm1Upper( AP, N );
	dpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dppcon: identity 4x4 lower (rcond=1)', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let i, p;
	for ( i = 0; i < N; i++ ) {
		// Diagonal in lower-packed at index (2*N - i + 1)*i/2
		p = ( i * ( ( 2 * N ) - i + 1 ) ) / 2;
		AP[ p ] = 1.0;
	}
	const anorm = packedNorm1Lower( AP, N );
	dpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'dppcon: diagonal 4x4 upper', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		AP[ ( ( i * ( i + 1 ) ) / 2 ) + i ] = diag[ i ];
	}
	const anorm = packedNorm1Upper( AP, N );
	dpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );

	// kappa(diag) = max/min = 4. rcond = 1/4
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dppcon: diagonal 4x4 lower', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i, p;
	for ( i = 0; i < N; i++ ) {
		p = ( i * ( ( 2 * N ) - i + 1 ) ) / 2;
		AP[ p ] = diag[ i ];
	}
	const anorm = packedNorm1Lower( AP, N );
	dpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'dppcon: well-conditioned tridiagonal 3x3 upper', function t() {
	// A = [[4,1,0],[1,4,1],[0,1,4]] symmetric, SPD
	const N = 3;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );

	// Upper: AP indices (i,j) = j*(j+1)/2 + i, i<=j

	// (0,0)=4 idx 0

	// (0,1)=1 idx 1, (1,1)=4 idx 2

	// (0,2)=0 idx 3, (1,2)=1 idx 4, (2,2)=4 idx 5
	AP[ 0 ] = 4.0;
	AP[ 1 ] = 1.0;
	AP[ 2 ] = 4.0;
	AP[ 3 ] = 0.0;
	AP[ 4 ] = 1.0;
	AP[ 5 ] = 4.0;
	const anorm = packedNorm1Upper( AP, N );
	dpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'dppcon: well-conditioned tridiagonal 4x4 lower', function t() {
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );

	// A = [[4,1,0,0],[1,4,1,0],[0,1,4,1],[0,0,1,4]]

	// Lower-packed: AP[ j*(2N-j-1)/2 + i ] for i>=j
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
	dpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'dppcon: ill-conditioned (Hilbert-like) 4x4 upper', function t() {
	// Use shifted Hilbert: A(i,j) = 1/(i+j+1) + small to keep SPD
	const N = 4;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			AP[ ( ( j * ( j + 1 ) ) / 2 ) + i ] = 1.0 / ( i + j + 1 );
		}
	}
	const anorm = packedNorm1Upper( AP, N );
	dpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] >= 0.0 && rcond[ 0 ] < 0.01, 'rcond should be small for Hilbert' );
});

test( 'dppcon: 5x5 SPD lower well-conditioned', function t() {
	const N = 5;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			if ( i === j ) {
				AP[ lp( i, j ) ] = 5.0;
			} else if ( ( i - j ) === 1 ) {
				AP[ lp( i, j ) ] = 1.0;
			} else {
				AP[ lp( i, j ) ] = 0.0;
			}
		}
	}
	const anorm = packedNorm1Lower( AP, N );
	dpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.3 );
});

test( 'dppcon: N=1 simple', function t() {
	const N = 1;
	const AP = new Float64Array( 1 );
	AP[ 0 ] = 4.0;
	const anorm = 4.0;
	dpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = dppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Float64Array( 3 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-12 ) );
});

// Regression: when the scaled solve inside the DLACN2 loop would overflow,
// the reference leaves the loop with GO TO 20, skipping the RCOND
// computation, so RCOND stays exactly 0. The second solve here grows to
// ~1/a^2 > 1/SMLNUM while EST is already ~3.5e307; the old `break` fell
// into `rcond = 1/ainvnm/anorm` and returned ~2.88e-308.
test( 'dppcon: an overflowing scaled solve leaves rcond exactly 0 (reference GO TO 20)', function t() {
	const a = 1.2e-154;
	[ 'upper', 'lower' ].forEach( function each( uplo ) {
		const rcond = new Float64Array( 1 );
		const info = dppcon( uplo, 2, new Float64Array( [ 1.0, 0.0, a ] ), 1, 0, 1.0, rcond, new Float64Array( 6 ), 1, 0, new Int32Array( 2 ), 1, 0 );
		assert.equal( info, 0, uplo + ': info' );
		assert.ok( Object.is( rcond[ 0 ], 0.0 ), uplo + ': rcond is exactly 0, got ' + rcond[ 0 ] );
	});
});

test( 'strided: inv(A) underflowing to zero leaves rcond = 0 (AINVNM = 0 guard)', function t() {
	// N = 1, factor 1e200: the two triangular solves give 1/1e200/1e200, which
	// underflows to 0 with scale = 1, so the estimator returns AINVNM = 0. The
	// reference then skips RCOND = (1/AINVNM)/ANORM and returns RCOND = 0, INFO = 0.
	[ 'upper', 'lower' ].forEach( function check( uplo ) {
		const rcond = new Float64Array( [ -1.0 ] );
		const A = new Float64Array( [ 1e200 ] );
		const info = dppcon( uplo, 1, A, 1, 0, 1.0, rcond, new Float64Array( 3 ), 1, 0, new Int32Array( 1 ), 1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( info, 0, uplo + ': info' );
		assert.ok( Object.is( rcond[ 0 ], 0.0 ), uplo + ': rcond is exactly 0, got ' + rcond[ 0 ] );
	});
});

test( 'dppcon: reference fixtures (anorm from dlansp, factor from dpptrf)', function t() {
	// Inputs from test/fortran/test_dppcon.f90 (unfactored packed matrices):
	const cases = [
		[ identity_upper, 'upper', 3, [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ] ],
		[ identity_lower, 'lower', 3, [ 1.0, 0.0, 0.0, 1.0, 0.0, 1.0 ] ],
		[ well_cond_upper, 'upper', 3, [ 4.0, 1.0, 3.0, 1.0, 1.0, 2.0 ] ],
		[ well_cond_lower, 'lower', 3, [ 4.0, 1.0, 1.0, 3.0, 1.0, 2.0 ] ],
		[ n_one, 'upper', 1, [ 5.0 ] ],
		[ fx_4x4_upper, 'upper', 4, [ 10.0, 1.0, 8.0, 2.0, 1.0, 6.0, 0.0, 1.0, 1.0, 5.0 ] ],
		[ fx_4x4_lower, 'lower', 4, [ 10.0, 1.0, 2.0, 0.0, 8.0, 1.0, 1.0, 6.0, 1.0, 5.0 ] ],
		[ ill_cond, 'upper', 3, [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0e-15 ] ]
	];
	let anorm;
	let rcond;
	let info;
	let uplo;
	let tc;
	let AP;
	let N;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ][ 0 ];
		uplo = cases[ k ][ 1 ];
		N = cases[ k ][ 2 ];
		AP = new Float64Array( cases[ k ][ 3 ] );
		anorm = dlansp( 'one-norm', uplo, N, AP, 1, 0, new Float64Array( N ), 1, 0 );
		assert.ok( close( anorm, tc.anorm, 1e-14 ), tc.name + ': anorm ' + anorm + ' vs ' + tc.anorm );
		assert.strictEqual( dpptrf( uplo, N, AP, 1, 0 ), 0, tc.name + ': dpptrf info' );
		rcond = new Float64Array( 1 );
		info = dppcon( uplo, N, AP, 1, 0, anorm, rcond, new Float64Array( 3 * N ), 1, 0, new Int32Array( N ), 1, 0 );
		assert.strictEqual( info, tc.info, tc.name + ': info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-12 ), tc.name + ': rcond ' + rcond[ 0 ] + ' vs ' + tc.rcond );
	}
});
