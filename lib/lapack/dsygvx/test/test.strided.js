
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsygvx from './../lib/strided.js';

// FIXTURES //

import itype1_v_a_l from './fixtures/itype1_v_a_l.json' with { type: 'json' };
import itype1_v_a_u from './fixtures/itype1_v_a_u.json' with { type: 'json' };
import itype1_n_a_l from './fixtures/itype1_n_a_l.json' with { type: 'json' };
import itype1_v_v_l from './fixtures/itype1_v_v_l.json' with { type: 'json' };
import itype1_v_i_l from './fixtures/itype1_v_i_l.json' with { type: 'json' };
import itype2_v_a_l from './fixtures/itype2_v_a_l.json' with { type: 'json' };
import itype3_v_a_l from './fixtures/itype3_v_a_l.json' with { type: 'json' };
import nonposdef_b from './fixtures/nonposdef_b.json' with { type: 'json' };
import itype3_v_a_u from './fixtures/itype3_v_a_u.json' with { type: 'json' };
import itype2_v_i_u from './fixtures/itype2_v_i_u.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (actual=' + actual.length + ', expected=' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* 4x4 diagonally dominant symmetric matrix A (column-major):
*   [10  1  0.5  0 ]
*   [ 1  8  0    0.5]
*   [0.5 0 12    1  ]
*   [ 0  0.5 1   6  ]
*/
function symA() {
	return new Float64Array([
		10, 1, 0.5, 0,
		1, 8, 0, 0.5,
		0.5, 0, 12, 1,
		0, 0.5, 1, 6
	]);
}

/**
* 4x4 SPD matrix B (column-major):
*   [4 1 0 0]
*   [1 5 1 0]
*   [0 1 6 1]
*   [0 0 1 3]
*/
function spdB() {
	return new Float64Array([
		4, 1, 0, 0,
		1, 5, 1, 0,
		0, 1, 6, 1,
		0, 0, 1, 3
	]);
}

/**
* Verify generalized eigenvector property for the given ITYPE.
* ITYPE=1: A*v = lambda*B*v
* ITYPE=2: A*B*v = lambda*v
* ITYPE=3: B*A*v = lambda*x
*/
function verifyGenEigenpairs( Aorig, Borig, N, itype, w, Z, M, tol, msg ) {
	let Lv, Rv, v, i, j, k, err, nrm;

	for ( k = 0; k < M; k++ ) {
		Lv = new Float64Array( N );
		Rv = new Float64Array( N );
		v = new Float64Array( N );

		// Extract eigenvector k (column k of Z)
		for ( i = 0; i < N; i++ ) {
			v[ i ] = Z[ i + k * N ];
		}

		if ( itype === 1 ) {
			// A*v = lambda*B*v
			for ( i = 0; i < N; i++ ) {
				Lv[ i ] = 0.0;
				Rv[ i ] = 0.0;
				for ( j = 0; j < N; j++ ) {
					Lv[ i ] += Aorig[ i + j * N ] * v[ j ];
					Rv[ i ] += Borig[ i + j * N ] * v[ j ];
				}
				Rv[ i ] *= w[ k ];
			}
		} else if ( itype === 2 ) {
			// A*B*v = lambda*v
			// Compute Bv first
			const Bv = new Float64Array( N );
			for ( i = 0; i < N; i++ ) {
				Bv[ i ] = 0.0;
				for ( j = 0; j < N; j++ ) {
					Bv[ i ] += Borig[ i + j * N ] * v[ j ];
				}
			}
			for ( i = 0; i < N; i++ ) {
				Lv[ i ] = 0.0;
				for ( j = 0; j < N; j++ ) {
					Lv[ i ] += Aorig[ i + j * N ] * Bv[ j ];
				}
				Rv[ i ] = w[ k ] * v[ i ];
			}
		} else if ( itype === 3 ) {
			// B*A*v = lambda*v
			const Av = new Float64Array( N );
			for ( i = 0; i < N; i++ ) {
				Av[ i ] = 0.0;
				for ( j = 0; j < N; j++ ) {
					Av[ i ] += Aorig[ i + j * N ] * v[ j ];
				}
			}
			for ( i = 0; i < N; i++ ) {
				Lv[ i ] = 0.0;
				for ( j = 0; j < N; j++ ) {
					Lv[ i ] += Borig[ i + j * N ] * Av[ j ];
				}
				Rv[ i ] = w[ k ] * v[ i ];
			}
		}

		err = 0.0;
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			err += ( Lv[ i ] - Rv[ i ] ) * ( Lv[ i ] - Rv[ i ] );
			nrm += v[ i ] * v[ i ];
		}
		err = Math.sqrt( err );
		nrm = Math.sqrt( nrm );
		assert.ok( err / ( nrm * ( ( w[ k ] === 0.0 ) ? 1.0 : Math.abs( w[ k ] ) ) ) < tol, msg + ': eigenpair ' + k + ' residual too large (' + err + ')' );
	}
}

function runDsygvx( itype, jobz, range, uplo, N, A, B, vl, vu, il, iu, abstol ) {
	const m = new Int32Array( 1 );
	const WORK = new Float64Array( Math.max( 256, 8 * N + 100 ) );
	const IWORK = new Int32Array( 5 * N + 10 );
	const IFAIL = new Int32Array( N + 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );

	const info = dsygvx( itype, jobz, range, uplo, N, A, 1, N, 0, B, 1, N, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
	return { info: info, M: m[ 0 ], w: w, Z: Z, IFAIL: IFAIL };
}

/**
* Asserts that IFAIL matches a reference fixture's `ifail` in the JS convention: 0-based indices, -1 where the reference stores 0 ('none').
*
* @private
* @param {Int32Array} IFAIL - computed IFAIL
* @param {Object} tc - fixture (no-op when it has no `ifail`)
*/
function assertIfail( IFAIL, tc ) {
	let i;
	if ( !tc.ifail ) {
		return;
	}
	for ( i = 0; i < tc.ifail.length; i++ ) {
		assert.equal( IFAIL[ i ], ( tc.ifail[ i ] === 0 ) ? -1 : tc.ifail[ i ] - 1, 'IFAIL[' + i + '] (reference ' + tc.ifail[ i ] + ')' );
	}
}

// TESTS //

test( 'dsygvx: ITYPE=1, JOBZ=V, RANGE=A, UPLO=L', function t() {
	const tc = itype1_v_a_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 1, 'compute-vectors', 'all', 'lower', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 1, r.w, r.Z, r.M, 1e-12, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=1, JOBZ=V, RANGE=A, UPLO=U', function t() {
	const tc = itype1_v_a_u;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 1, 'compute-vectors', 'all', 'upper', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 1, r.w, r.Z, r.M, 1e-12, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=1, JOBZ=N, RANGE=A, UPLO=L', function t() {
	const tc = itype1_n_a_l;
	const A = symA();
	const B = spdB();
	const r = runDsygvx( 1, 'no-vectors', 'all', 'lower', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dsygvx: ITYPE=1, JOBZ=V, RANGE=V, UPLO=L (value range [1.5, 2.5])', function t() {
	const tc = itype1_v_v_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 1, 'compute-vectors', 'value', 'lower', 4, A, B, 1.5, 2.5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 1, r.w, r.Z, r.M, 1e-12, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=1, JOBZ=V, RANGE=I, UPLO=L (0-based index 1..2)', function t() {
	const tc = itype1_v_i_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 1, 'compute-vectors', 'index', 'lower', 4, A, B, 0, 0, 1, 2, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 1, r.w, r.Z, r.M, 1e-12, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=2, JOBZ=V, RANGE=A, UPLO=L', function t() {
	const tc = itype2_v_a_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 2, 'compute-vectors', 'all', 'lower', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 2, r.w, r.Z, r.M, 1e-10, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=3, JOBZ=V, RANGE=A, UPLO=L', function t() {
	const tc = itype3_v_a_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 3, 'compute-vectors', 'all', 'lower', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 3, r.w, r.Z, r.M, 1e-10, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: N=0 quick return', function t() {
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const r = runDsygvx( 1, 'compute-vectors', 'all', 'lower', 0, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'dsygvx: non-positive-definite B returns INFO > N', function t() {
	const tc = nonposdef_b;
	// 3x3 symmetric A
	const A = new Float64Array([
		2, 1, 0,
		1, 3, 1,
		0, 1, 2
	]);
	// Non-positive-definite B
	const B = new Float64Array([
		1, 2, 0,
		2, 1, 0,
		0, 0, 1
	]);
	const r = runDsygvx( 1, 'compute-vectors', 'all', 'lower', 3, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.ok( r.info > 3, 'info should be > N for non-posdef B' );
});

test( 'dsygvx: ITYPE=3, JOBZ=V, RANGE=A, UPLO=U', function t() {
	const tc = itype3_v_a_u;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 3, 'compute-vectors', 'all', 'upper', 4, A, B, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 3, r.w, r.Z, r.M, 1e-10, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: ITYPE=2, JOBZ=V, RANGE=I, UPLO=U (0-based index 0..1)', function t() {
	const tc = itype2_v_i_u;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 2, 'compute-vectors', 'index', 'upper', 4, A, B, 0, 0, 0, 1, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 2, r.w, r.Z, r.M, 1e-10, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsygvx: IFAIL is 0-based with -1 for none (reference fixture itype1_v_v_l: IFAIL = 0 0)', function t() {
	const tc = itype1_v_v_l;
	const Aorig = symA();
	const Borig = spdB();
	const A = new Float64Array( Aorig );
	const B = new Float64Array( Borig );
	const r = runDsygvx( 1, 'compute-vectors', 'value', 'lower', 4, A, B, 1.5, 2.5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyGenEigenpairs( Aorig, Borig, 4, 1, r.w, r.Z, r.M, 1e-12, 'eigenpairs' );
	assert.deepEqual( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ), tc.ifail.map( function toJs( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	}), 'IFAIL' );
	assert.ok( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ).every( function isNone( v ) {
		return v === -1;
	}), 'every eigenvector converged: IFAIL is -1 (reference 0)' );
});

// 0-based il and iu (ticket 0174) //

test( 'dsygvx: range index with il = 0 and iu = N-1 (0-based) is bit-identical to range all (dsyevx\'s all-eigenvalues path)', function t() {
	const jobs = [ 'no-vectors', 'compute-vectors' ];
	let full;
	let all;
	let k;
	for ( k = 0; k < jobs.length; k++ ) {
		all = runDsygvx( 1, jobs[ k ], 'all', 'lower', 4, symA(), spdB(), 0, 0, 0, 0, 0 );
		full = runDsygvx( 1, jobs[ k ], 'index', 'lower', 4, symA(), spdB(), 0, 0, 0, 3, 0 );
		assert.equal( full.info, 0, jobs[ k ] + ': info' );
		assert.equal( full.M, 4, jobs[ k ] + ': M' );
		assert.deepStrictEqual( full.w, all.w, jobs[ k ] + ': w' );
		assert.deepStrictEqual( full.Z, all.Z, jobs[ k ] + ': Z' );
	}
});

test( 'dsygvx: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
	const N = 4;
	assert.throws( function bad() {
		runDsygvx( 1, 'no-vectors', 'index', 'lower', N, symA(), spdB(), 0, 0, -1, 2, 0 );
	}, /Sixteenth argument/, 'il = -1' );
	assert.throws( function bad() {
		runDsygvx( 1, 'no-vectors', 'index', 'lower', N, symA(), spdB(), 0, 0, N, N, 0 );
	}, /Sixteenth argument/, 'il = N' );
	assert.throws( function bad() {
		runDsygvx( 1, 'no-vectors', 'index', 'lower', N, symA(), spdB(), 0, 0, 0, N, 0 );
	}, /Seventeenth argument/, 'iu = N' );
	assert.throws( function bad() {
		runDsygvx( 1, 'no-vectors', 'index', 'lower', N, symA(), spdB(), 0, 0, 2, 1, 0 );
	}, /Seventeenth argument/, 'iu < il' );
	assert.equal( runDsygvx( 1, 'no-vectors', 'index', 'lower', N, symA(), spdB(), 0, 0, 3, 3, 0 ).M, 1, 'il = iu = N-1' );
	assert.equal( runDsygvx( 1, 'no-vectors', 'index', 'lower', 0, new Float64Array( 1 ), new Float64Array( 1 ), 0, 0, 0, -1, 0 ).info, 0, 'N = 0: il = 0, iu = -1' );
	assert.throws( function bad() {
		runDsygvx( 1, 'no-vectors', 'index', 'lower', 0, new Float64Array( 1 ), new Float64Array( 1 ), 0, 0, 0, 0, 0 );
	}, /Seventeenth argument/, 'N = 0: iu = 0' );
});
