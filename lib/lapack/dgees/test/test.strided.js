

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgees from './../lib/strided.js';
import dgehrd from './../../dgehrd/lib/base.js';
import { importWithDependencies } from './../../../../test/harness/constants.js';

// FIXTURES //

import nn_basic_3x3_tri from './fixtures/nn_basic_3x3_tri.json' with { type: 'json' };
import vn_3x3_general from './fixtures/vn_3x3_general.json' with { type: 'json' };
import vs_select_positive_real from './fixtures/vs_select_positive_real.json' with { type: 'json' };
import n_0 from './fixtures/n_0.json' with { type: 'json' };
import n_1 from './fixtures/n_1.json' with { type: 'json' };
import n_2_complex_eigs from './fixtures/n_2_complex_eigs.json' with { type: 'json' };
import vn_4x4_general from './fixtures/vn_4x4_general.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

function fromFortranColMajor( arr, N, LDA ) {
	const out = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out[ i + j * N ] = arr[ i + j * LDA ];
		}
	}
	return out;
}

function selectPosReal( wr ) {
	return wr > 0.0;
}

function selectNone() {
	return false;
}

function runDgees( jobvs, sort, select, N, Adata ) {
	const A = new Float64Array( Adata );
	const VS = new Float64Array( N * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const sdim = new Float64Array( 1 );
	const WORK = new Float64Array( Math.max( 200, 10 * N ) );
	const BWORK = new Uint8Array( N );

	const info = dgees( jobvs, sort, select, N, A, 1, N, 0, sdim, WR, 1, 0, WI, 1, 0, VS, 1, N, 0, WORK, 1, 0, BWORK, 1, 0 );

	return { 'info': info, 'A': A, 'VS': VS, 'WR': WR, 'WI': WI, 'sdim': sdim[ 0 ] };
}

// TESTS //

test( 'dgees: NN basic 3x3 tri', function t() {
	const tc = nn_basic_3x3_tri;
	const N = 3;
	const A = fromFortranColMajor( [
		2, 0, 0, 0,
		1, 3, 0, 0,
		0, 1, 4, 0,
		0, 0, 0, 0
	], N, 4 );
	const res = runDgees( 'no-vectors', 'none', selectNone, N, A );

	assert.equal( res.info, tc.info );
	assert.equal( res.sdim, tc.SDIM );
	const sortedWR = Array.from( res.WR ).sort();
	assertArrayClose( sortedWR, [ 2.0, 3.0, 4.0 ], 1e-12, 'WR' );
});

test( 'dgees: VN 3x3 general', function t() {
	const tc = vn_3x3_general;
	const N = 3;
	const A = fromFortranColMajor( [
		1, 4, 7, 0,
		2, 5, 8, 0,
		3, 6, 0, 0,
		0, 0, 0, 0
	], N, 4 );
	const res = runDgees( 'compute-vectors', 'none', selectNone, N, A );

	assert.equal( res.info, tc.info );
	assert.equal( res.sdim, tc.SDIM );

	const expectedWR = tc.WR.slice( 0, N ).sort( function( a, b ) { return a - b; } );
	const actualWR = Array.from( res.WR ).sort( function( a, b ) { return a - b; } );
	assertArrayClose( actualWR, expectedWR, 1e-12, 'WR' );
});

test( 'dgees: VS select positive real', function t() {
	const tc = vs_select_positive_real;
	const N = 3;
	const A = fromFortranColMajor( [
		0, -1, 0, 0,
		1, 0, 0, 0,
		0, 0, 2, 0,
		0, 0, 0, 0
	], N, 4 );
	const res = runDgees( 'compute-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, tc.info );
	assert.equal( res.sdim, tc.SDIM );
	assertClose( res.WR[ 0 ], 2.0, 1e-12, 'WR[0]' );
});

test( 'dgees: N=0', function t() {
	const tc = n_0;
	const A = new Float64Array( 0 );
	const VS = new Float64Array( 0 );
	const WR = new Float64Array( 0 );
	const WI = new Float64Array( 0 );
	const sdim = new Float64Array( 1 );
	const WORK = new Float64Array( 200 );
	const BWORK = new Uint8Array( 0 );

	const info = dgees( 'no-vectors', 'none', selectNone, 0, A, 1, 0, 0, sdim, WR, 1, 0, WI, 1, 0, VS, 1, 0, 0, WORK, 1, 0, BWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( sdim[ 0 ], tc.SDIM );
});

test( 'dgees: N=1', function t() {
	const tc = n_1;
	const N = 1;
	const A = new Float64Array([ 5.0 ]);
	const res = runDgees( 'compute-vectors', 'none', selectNone, N, A );

	assert.equal( res.info, tc.info );
	assertClose( res.WR[ 0 ], 5.0, 1e-12, 'WR[0]' );
	assertClose( res.WI[ 0 ], 0.0, 1e-12, 'WI[0]' );
	assertClose( res.VS[ 0 ], 1.0, 1e-12, 'VS[0]' );
});

test( 'dgees: N=2 complex eigs', function t() {
	const tc = n_2_complex_eigs;
	const N = 2;
	const A = new Float64Array([
		0.0, -1.0,
		1.0, 0.0
	]);
	const res = runDgees( 'compute-vectors', 'none', selectNone, N, A );

	assert.equal( res.info, tc.info );
	assertClose( res.WR[ 0 ], 0.0, 1e-12, 'WR[0]' );
	assertClose( res.WR[ 1 ], 0.0, 1e-12, 'WR[1]' );
	assertClose( Math.abs( res.WI[ 0 ] ), 1.0, 1e-12, '|WI[0]|' );
	assertClose( Math.abs( res.WI[ 1 ] ), 1.0, 1e-12, '|WI[1]|' );
	assertClose( res.WI[ 0 ] + res.WI[ 1 ], 0.0, 1e-12, 'conjugate' );
});

test( 'dgees: VN 4x4 general', function t() {
	const tc = vn_4x4_general;
	const N = 4;
	const A = fromFortranColMajor( [
		4, 0, 2, 0,
		1, 3, 1, 0,
		2, 1, 1, 1,
		0, 1, 0, 2
	], N, N );
	const res = runDgees( 'compute-vectors', 'none', selectNone, N, A );

	assert.equal( res.info, tc.info );

	const expectedWR = tc.WR.slice( 0, N ).sort( function( a, b ) { return a - b; } );
	const actualWR = Array.from( res.WR ).sort( function( a, b ) { return a - b; } );
	assertArrayClose( actualWR, expectedWR, 1e-10, 'WR' );
});

test( 'dgees: verify Schur decomposition A = Z*T*Z^T', function t() {
	const N = 3;
	const Aorig = new Float64Array([
		1, 4, 7,
		2, 5, 8,
		3, 6, 0
	]);
	const A = new Float64Array( Aorig );
	const VS = new Float64Array( N * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const sdim = new Float64Array( 1 );
	const WORK = new Float64Array( 200 );
	const BWORK = new Uint8Array( N );

	const info = dgees( 'compute-vectors', 'none', selectNone, N, A, 1, N, 0, sdim, WR, 1, 0, WI, 1, 0, VS, 1, N, 0, WORK, 1, 0, BWORK, 1, 0 );
	assert.equal( info, 0 );

	// Verify: Z^T * Aorig * Z ~= T
	const tmp = new Float64Array( N * N );
	const result = new Float64Array( N * N );
	let i, j, k, s;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			s = 0;
			for ( k = 0; k < N; k++ ) {
				s += VS[ k + i * N ] * Aorig[ k + j * N ];
			}
			tmp[ i + j * N ] = s;
		}
	}
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			s = 0;
			for ( k = 0; k < N; k++ ) {
				s += tmp[ i + k * N ] * VS[ k + j * N ];
			}
			result[ i + j * N ] = s;
		}
	}

	assertArrayClose( Array.from( result ), Array.from( A ), 1e-10, 'Z^T*A*Z = T' );
});

test( 'dgees: SORT=S with select that triggers eigenvalue reordering', function t() {
	const N = 4;
	// Matrix with eigenvalues that are both positive and negative real parts
	// so that sorting by selectPosReal will reorder them.
	// Use a block diagonal matrix with known eigenvalues:
	// Block 1: [[0, -2], [2, 0]] -> eigenvalues +/-2i
	// Block 2: [[3, 0], [0, -1]] -> eigenvalues 3, -1
	const A = new Float64Array([
		0, 2, 0, 0,
		-2, 0, 0, 0,
		0, 0, 3, 0,
		0, 0, 0, -1
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	// selectPosReal selects eigenvalues with wr > 0.
	// Eigenvalue 3 has wr=3 > 0, so sdim >= 1.
	assert.ok( res.sdim >= 1, 'sdim should be at least 1, got ' + res.sdim );
	// The selected eigenvalue (wr=3) should appear first on the diagonal
	assertClose( res.WR[ 0 ], 3.0, 1e-10, 'first eigenvalue should be 3' );
});

test( 'dgees: SORT=S with larger 5x5 matrix and multiple selected eigenvalues', function t() {
	const N = 5;

	const selectLargeReal = function selectLargeReal( wr ) {
		return wr > 1.0;
	};

	// 5x5 matrix with eigenvalues roughly at -2, -1, 0, 2, 5
	// (upper triangular so eigenvalues are diagonal entries)
	const A = new Float64Array([
		-2, 0, 0, 0, 0,
		1, -1, 0, 0, 0,
		0, 1, 0, 0, 0,
		0, 0, 1, 2, 0,
		0, 0, 0, 1, 5
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectLargeReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	// selectLargeReal selects eigenvalues with wr > 1.0, which are 2 and 5
	assert.equal( res.sdim, 2, 'sdim should be 2' );
	// The first two diagonal entries of T should be the selected eigenvalues (2 and 5)
	const selectedWR = [ res.WR[ 0 ], res.WR[ 1 ] ].sort( function( a, b ) { return a - b; } );
	assertClose( selectedWR[ 0 ], 2.0, 1e-10, 'selected WR[0]' );
	assertClose( selectedWR[ 1 ], 5.0, 1e-10, 'selected WR[1]' );
});

test( 'dgees: SORT=S with SDIM verification for complex conjugate pair', function t() {
	const N = 4;
	// Matrix with a complex conjugate pair and two real eigenvalues.
	// If the select function picks a complex conjugate pair, sdim should include both.

	const selectAll = function selectAll() {
		return true;
	};

	// [[1, -1, 0, 0], [1, 1, 0, 0], [0, 0, 3, 0], [0, 0, 0, -2]]
	// Eigenvalues: 1+i, 1-i, 3, -2
	const A = new Float64Array([
		1, 1, 0, 0,
		-1, 1, 0, 0,
		0, 0, 3, 0,
		0, 0, 0, -2
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectAll, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	assert.equal( res.sdim, 4, 'sdim should be 4 when all eigenvalues selected' );
});

test( 'dgees: SORT=S with select returning false for all (sdim=0)', function t() {
	const N = 3;
	const A = new Float64Array([
		2, 0, 0,
		1, 3, 0,
		0, 1, 4
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectNone, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	assert.equal( res.sdim, 0, 'sdim should be 0' );
});

test( 'dgees: JOBVS=N with SORT=S', function t() {
	const N = 3;
	const A = new Float64Array([
		2, 0, 0,
		1, 3, 0,
		0, 1, 4
	]);
	const res = runDgees( 'no-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	assert.ok( res.sdim >= 0, 'sdim should be non-negative' );
});

test( 'dgees: very small matrix elements trigger scaling path (anrm < SMLNUM)', function t() {
	const N = 3;
	const scale = 1e-155; // well below sqrt(SMLNUM/EPS)
	const A = new Float64Array([
		2 * scale, 0, 0,
		1 * scale, 3 * scale, 0,
		0, 1 * scale, 4 * scale
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	// Eigenvalues should be 2*scale, 3*scale, 4*scale (all positive)
	assert.equal( res.sdim, 3, 'all eigenvalues positive' );
	const sortedWR = Array.from( res.WR ).sort( function( a, b ) { return a - b; } );
	assertClose( sortedWR[ 0 ], 2 * scale, 1e-6, 'WR[0]' );
	assertClose( sortedWR[ 1 ], 3 * scale, 1e-6, 'WR[1]' );
	assertClose( sortedWR[ 2 ], 4 * scale, 1e-6, 'WR[2]' );
});

test( 'dgees: very large matrix elements trigger scaling path (anrm > BIGNUM)', function t() {
	const N = 3;
	const scale = 1e155; // well above BIGNUM = 1/sqrt(SMLNUM/EPS)
	const A = new Float64Array([
		2 * scale, 0, 0,
		1 * scale, 3 * scale, 0,
		0, 1 * scale, 4 * scale
	]);
	const res = runDgees( 'compute-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	assert.equal( res.sdim, 3, 'all eigenvalues positive' );
	const sortedWR = Array.from( res.WR ).sort( function( a, b ) { return a - b; } );
	assertClose( sortedWR[ 0 ], 2 * scale, 1e-6, 'WR[0]' );
	assertClose( sortedWR[ 1 ], 3 * scale, 1e-6, 'WR[1]' );
	assertClose( sortedWR[ 2 ], 4 * scale, 1e-6, 'WR[2]' );
});

test( 'dgees: 6x6 matrix to exercise larger dimension paths', function t() {
	const N = 6;
	let i;
	const A = new Float64Array( N * N );
	// Create a matrix with known structure: tridiagonal + perturbation
	for ( i = 0; i < N; i++ ) {
		A[ i + i * N ] = ( i + 1 ) * 2.0; // diagonal
	}
	for ( i = 0; i < N - 1; i++ ) {
		A[ i + ( i + 1 ) * N ] = 1.0; // superdiagonal
		A[ ( i + 1 ) + i * N ] = 0.5; // subdiagonal
	}

	const res = runDgees( 'compute-vectors', 'sort', selectPosReal, N, A );

	assert.equal( res.info, 0, 'info should be 0' );
	// All eigenvalues should be positive for this matrix
	assert.equal( res.sdim, N, 'all eigenvalues should be positive' );
});

test( 'dgees: the reference minimum WORK (3*N) suffices past the blocking threshold (ticket 0100)', function t() {
	let seed = 7;
	let opt, err, sum, r, i, j, k, l;
	function rnd() {
		seed = ( seed * 16807 ) % 2147483647;
		return ( seed / 2147483647 ) - 0.5;
	}
	function selectFn( wr ) {
		return wr > 0.0;
	}
	function run( jobvs, sort, N, A0, lwork ) {
		const A = new Float64Array( A0 );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		const VS = new Float64Array( N * N );
		const sdim = new Int32Array( 1 );
		const info = dgees( jobvs, sort, ( sort === 'sort' ) ? selectFn : null, N, A, 1, N, 0, sdim, WR, 1, 0, WI, 1, 0, VS, 1, N, 0, new Float64Array( lwork ), 1, 0, new Uint8Array( N ), 1, 0 );
		return [ info, Array.from( WR ), Array.from( WI ), VS, A, sdim[ 0 ] ];
	}
	const N = 40; // > NB+1 so the optimum blocks dgehrd; <= NMIN so dhseqr does not adapt to the length
	const A0 = new Float64Array( N * N );
	for ( i = 0; i < A0.length; i++ ) {
		A0[ i ] = rnd();
	}
	opt = run( 'compute-vectors', 'sort', N, A0, 200 * N );
	r = run( 'compute-vectors', 'sort', N, A0, 3 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	assert.equal( r[ 5 ], opt[ 5 ], 'sdim' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( r[ 1 ][ i ] - opt[ 1 ][ i ] ) < 1e-12, 'WR[' + i + ']' );
		assert.ok( Math.abs( r[ 2 ][ i ] - opt[ 2 ][ i ] ) < 1e-12, 'WI[' + i + ']' );
	}
	// A = VS * T * VS^T:
	err = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( k = 0; k < N; k++ ) {
				for ( l = 0; l < N; l++ ) {
					sum += r[ 3 ][ i + ( k * N ) ] * r[ 4 ][ k + ( l * N ) ] * r[ 3 ][ j + ( l * N ) ];
				}
			}
			err = Math.max( err, Math.abs( sum - A0[ i + ( j * N ) ] ) );
		}
	}
	assert.ok( err < 1e-12, 'A = Z*T*Z^T (' + err + ')' );
	r = run( 'no-vectors', 'none', N, A0, 3 * N );
	assert.equal( r[ 0 ], 0, 'info' );
	opt = run( 'no-vectors', 'none', N, A0, 200 * N );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Math.abs( r[ 1 ][ i ] - opt[ 1 ][ i ] ) < 1e-12, 'WR[' + i + ']' );
		assert.ok( Math.abs( r[ 2 ][ i ] - opt[ 2 ][ i ] ) < 1e-12, 'WI[' + i + ']' );
	}

	// One below the reference minimum throws:
	assert.throws( function throws() {
		run( 'compute-vectors', 'none', N, A0, ( 3 * N ) - 1 );
	}, /WORK array must have at least 120 elements/ );
});

test( 'dgees: BWORK one element shorter than the declared N throws RangeError, with sort = none too (ticket 0107)', function t() {
	const N = 3;
	function call( sort, BWORK, offsetBWork ) {
		return dgees( 'no-vectors', sort, function select() {
			return true;
		}, N, new Float64Array( N * N ), 1, N, 0, new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 3 * N ), 1, 0, BWORK, 1, offsetBWork ); // eslint-disable-line max-len
	}
	assert.throws( function short() {
		call( 'sort', new Uint8Array( N - 1 ), 0 );
	}, /BWORK array must have at least 3 elements from offset 0/ );
	assert.throws( function shortUnsorted() {
		call( 'none', new Uint8Array( N - 1 ), 0 );
	}, /BWORK array must have at least 3 elements from offset 0/ );
	assert.throws( function shortFromOffset() {
		call( 'sort', new Uint8Array( N ), 1 );
	}, /BWORK array must have at least 3 elements from offset 1/ );
	assert.doesNotThrow( function atMinimum() {
		call( 'sort', new Uint8Array( N + 1 ), 1 );
	});
});

/**
* Returns a 2x2 tiny-norm block whose standardized Schur form has a subdiagonal that underflows to zero when the scaling is undone.
*
* The block `[ d, b; c, 0 ]` (`b = 1e-300`, `c = -2^-1073`, `d = 6e-312`) has a complex pair with imaginary part about `1e-312`. Scaled up by `SMLNUM/1e-300`, `dlanv2` equalizes the diagonal and leaves a subdiagonal smaller than `2^-1075` in the original units, so `dlascl` returns it as zero.
*
* @private
* @returns {Object} entries `d`, `b`, `c`
*/
function underflowBlock() {
	return {
		'd': 6e-312,
		'b': 1e-300,
		'c': -2.0 * Math.pow( 2.0, -1074 )
	};
}

test( 'dgees: tiny-norm (scaled) matrix whose 2x2 block splits when unscaled reports two real eigenvalues (WI = 0)', function t() {
	const blk = underflowBlock();
	const r = runDgees( 'no-vectors', 'none', selectNone, 2, [ blk.d, blk.c, blk.b, 0.0 ] );
	assert.equal( r.info, 0, 'info' );

	// The unscaled subdiagonal is zero, so T is upper triangular and its diagonal holds the eigenvalues:
	assert.ok( r.A[ 1 ] === 0.0, 'T(1,0) underflowed' );
	assert.equal( r.WI[ 0 ], 0.0, 'WI[0]' );
	assert.equal( r.WI[ 1 ], 0.0, 'WI[1]' );
	assert.equal( r.WR[ 0 ], r.A[ 0 ], 'WR[0] = T(0,0)' );
	assert.equal( r.WR[ 1 ], r.A[ 3 ], 'WR[1] = T(1,1)' );
	assertClose( r.WR[ 0 ] + r.WR[ 1 ], blk.d, 1e-10, 'trace' );
});

test( 'dgees: after a QR failure on a scaled matrix, a converged 2x2 block that splits when unscaled reports WI = 0', async function t() {
	const blk = underflowBlock();
	const N = 5;
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dgehrd/lib/base.js': function nanDgehrd( n, ilo, ihi, H, sh1, sh2, oH ) {
			const out = dgehrd.apply( null, arguments ); // eslint-disable-line prefer-rest-params
			// A NaN in the leading 3x3 block of H keeps dhseqr from converging there:
			H[ oH ] = NaN;
			return out;
		}
	});
	const A = new Float64Array( N * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const B1 = [ [ 2.0, 1.0, 3.0 ], [ 1.0, -1.0, 2.0 ], [ 4.0, 1.0, 1.0 ] ];
	let info;
	let i;
	let j;

	// Block upper triangular: B1 (rows 0..2) above the 2x2 block (rows 3..4), so dgehrd leaves the 2x2 block as is:
	for ( i = 0; i < 3; i++ ) {
		for ( j = 0; j < 3; j++ ) {
			A[ i + ( j * N ) ] = B1[ i ][ j ] * 1e-300;
		}
		A[ i + ( 3 * N ) ] = 0.5e-300;
		A[ i + ( 4 * N ) ] = 0.5e-300;
	}
	A[ 3 + ( 3 * N ) ] = blk.d;
	A[ 4 + ( 3 * N ) ] = blk.c;
	A[ 3 + ( 4 * N ) ] = blk.b;
	info = mod.default( 'no-vectors', 'none', selectNone, N, A, 1, N, 0, new Int32Array( 1 ), WR, 1, 0, WI, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 200 ), 1, 0, new Uint8Array( N ), 1, 0 ); // eslint-disable-line max-len

	// Eigenvalues 1..3 (1-based) did not converge; 4..5 (the 2x2 block) did:
	assert.equal( info, 3, 'info' );
	assert.ok( A[ 4 + ( 3 * N ) ] === 0.0, 'T(4,3) underflowed' );
	assert.equal( WI[ 3 ], 0.0, 'WI[3]' );
	assert.equal( WI[ 4 ], 0.0, 'WI[4]' );
	assert.equal( WR[ 3 ], A[ 3 + ( 3 * N ) ], 'WR[3] = T(3,3)' );
	assert.equal( WR[ 4 ], A[ 4 + ( 4 * N ) ], 'WR[4] = T(4,4)' );
	assertClose( WR[ 3 ] + WR[ 4 ], blk.d, 1e-10, 'trace of the block' );
});
