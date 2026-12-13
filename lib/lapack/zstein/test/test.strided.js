// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zstein from './../lib/strided.js';
import dstebz from './../../dstebz/lib/strided.js';

// FIXTURES //

import basic_5x5_all from './fixtures/basic_5x5_all.json' with { type: 'json' };
import partial_2of5 from './fixtures/partial_2of5.json' with { type: 'json' };
import two_blocks from './fixtures/two_blocks.json' with { type: 'json' };
import approx_shifts_last_row_dominant from './fixtures/approx_shifts_last_row_dominant.json' with { type: 'json' };
import approx_shifts_interior_row_dominant from './fixtures/approx_shifts_interior_row_dominant.json' with { type: 'json' };
import ifail_second_vector from './fixtures/ifail_second_vector.json' with { type: 'json' };
import n_equals_1 from './fixtures/n_equals_1.json' with { type: 'json' };
import n_equals_0 from './fixtures/n_equals_0.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Converts a reference (Fortran, 1-based) IBLOCK or ISPLIT fixture to the 0-based values the JS takes.
*
* @private
* @param {Array<integer>} arr - reference values
* @returns {Array<integer>} 0-based values
*/
function ref0( arr ) {
	return arr.map( function toZeroBased( v ) {
		return v - 1;
	});
}

/**
* Converts a reference IFAIL fixture (1-based indices, 0 for none) to the JS convention (0-based indices, -1 for none).
*
* @private
* @param {Array<integer>} arr - reference values
* @returns {Array<integer>} JS values
*/
function ifail0( arr ) {
	return arr.map( function toZeroBased( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	});
}

/**
* Extract real parts of column j (0-based) from interleaved complex column-major array.
* Each complex element is 2 doubles. N rows, stride = 2*N per column.
*/
function getRealColumn( zv, N, j ) {
	const col = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		col[ i ] = zv[ j * 2 * N + i * 2 ]; // real part
	}
	return col;
}

function dot( a, b ) {
	let s = 0.0;
	let i;
	for ( i = 0; i < a.length; i++ ) {
		s += a[ i ] * b[ i ];
	}
	return s;
}

function checkOrthogonalityComplex( zv, N, M, tol ) {
	let ci, cj, v, expected, i, j;
	for ( i = 0; i < M; i++ ) {
		ci = getRealColumn( zv, N, i );
		for ( j = i; j < M; j++ ) {
			cj = getRealColumn( zv, N, j );
			v = dot( ci, cj );
			expected = ( i === j ) ? 1.0 : 0.0;
			assertClose( v, expected, tol, 'Z(:,' + i + ')^H * Z(:,' + j + ')' );
		}
	}
}

// TESTS //

test( 'zstein: basic 5x5, all eigenvectors', function t() {
	const tc = basic_5x5_all;
	const N = 5;
	const M = 5;
	const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0, 2.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const w = new Float64Array( tc.w );
	const IBLOCK = new Int32Array( ref0( tc.iblock ) );
	const ISPLIT = new Int32Array( ref0( tc.isplit ) );
	const Z = new Complex128Array( N * M );
	const WORK = new Float64Array( 5 * N );
	const IWORK = new Int32Array( N );
	const IFAIL = new Int32Array( M );

	// strides for Z: column-major, each element is 1 complex, stride1=1, stride2=N
	const info = zstein( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );

	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( IFAIL ), [ -1, -1, -1, -1, -1 ], 'ifail' );

	const zv = reinterpret( Z, 0 );

	// Check imaginary parts are zero
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			assertClose( zv[ j * 2 * N + i * 2 + 1 ], 0.0, 1e-14, 'imag Z[' + i + ',' + j + ']' );
		}
	}

	// Check orthogonality
	checkOrthogonalityComplex( zv, N, M, 1e-12 );

	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( zv ), tc.Z, 'Z' );
		return;
	}

	// In the default mode dnrm2 keeps its own summation order (ticket 0133): compare the real parts normwise, each
	// column up to sign, since entries that are mathematically zero sit at rounding level with either sign.
	let scale = 0.0;
	for ( i = 0; i < tc.Z.length; i++ ) {
		scale = Math.max( scale, Math.abs( tc.Z[ i ] ) );
	}
	for ( j = 0; j < M; j++ ) {
		const colActual = getRealColumn( zv, N, j );
		const colExpected = getRealColumn( tc.Z, N, j );
		let sign = 1.0;
		for ( i = 0; i < N; i++ ) {
			if ( Math.abs( colExpected[ i ] ) > 1e-10 ) {
				sign = ( colActual[ i ] * colExpected[ i ] > 0 ) ? 1.0 : -1.0;
				break;
			}
		}
		for ( i = 0; i < N; i++ ) {
			assert.ok( Math.abs( ( colActual[ i ] * sign ) - colExpected[ i ] ) / scale <= 1e-12, 'Z[' + i + ',' + j + ']: expected ' + colExpected[ i ] + ', got ' + ( colActual[ i ] * sign ) );
		}
	}
});

test( 'zstein: partial 2 of 5 eigenvectors', function t() {
	const tc = partial_2of5;
	const N = 5;
	const M = 2;
	const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0, 2.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const w = new Float64Array( tc.w );
	const IBLOCK = new Int32Array( [ 0, 0 ] ); // 0-based (reference: 1 1)
	const ISPLIT = new Int32Array( [ 4 ] ); // 0-based (reference: 5)
	const Z = new Complex128Array( N * M );
	const WORK = new Float64Array( 5 * N );
	const IWORK = new Int32Array( N );
	const IFAIL = new Int32Array( M );

	const info = zstein( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );

	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( IFAIL ), [ -1, -1 ], 'ifail' );

	const zv = reinterpret( Z, 0 );
	checkOrthogonalityComplex( zv, N, M, 1e-12 );
});

test( 'zstein: n_equals_1', function t() {
	const tc = n_equals_1;
	const N = tc.N;
	const M = tc.M;
	const d = new Float64Array( [ 3.0 ] );
	const e = new Float64Array( 0 );
	const w = new Float64Array( [ 3.0 ] );
	const IBLOCK = new Int32Array( [ 0 ] );
	const ISPLIT = new Int32Array( [ 0 ] );
	const Z = new Complex128Array( 1 );
	const WORK = new Float64Array( 5 );
	const IWORK = new Int32Array( 1 );
	const IFAIL = new Int32Array( 1 );
	let zv;
	let i;

	const info = zstein( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, 1, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );

	assert.equal( info, tc.info, 'info' );
	zv = reinterpret( Z, 0 );
	assert.equal( zv.length, tc.Z.length, 'Z length' );
	for ( i = 0; i < tc.Z.length; i++ ) {
		assertClose( zv[ i ], tc.Z[ i ], 1e-14, 'Z[' + i + ']' );
	}
});

test( 'zstein: n_equals_0', function t() {
	const tc = n_equals_0;
	const info = zstein( 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );

	assert.equal( info, tc.info, 'info' );
});

test( 'zstein: two blocks', function t() {
	const tc = two_blocks;
	const N = 5;
	const M = 5;
	const d = new Float64Array( [ 4.0, 4.0, 4.0, 3.0, 3.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 0.0, 0.5 ] );
	const w = new Float64Array( tc.w );
	const IBLOCK = new Int32Array( ref0( tc.iblock ) );
	const ISPLIT = new Int32Array( ref0( tc.isplit ) );
	const Z = new Complex128Array( N * M );
	const WORK = new Float64Array( 5 * N );
	const IWORK = new Int32Array( N );
	const IFAIL = new Int32Array( M );

	const info = zstein( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );

	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( IFAIL ), [ -1, -1, -1, -1, -1 ], 'ifail' );

	const zv = reinterpret( Z, 0 );

	// Verify block structure
	let i, j;
	for ( j = 0; j < 3; j++ ) {
		for ( i = 3; i < 5; i++ ) {
			assertClose( zv[ j * 2 * N + i * 2 ], 0.0, 1e-14, 'Z[' + i + ',' + j + '] real should be zero' );
		}
	}
	for ( j = 3; j < 5; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			assertClose( zv[ j * 2 * N + i * 2 ], 0.0, 1e-14, 'Z[' + i + ',' + j + '] real should be zero' );
		}
	}
});

test( 'zstein: non-converged eigenvector is still normalized (label 100 falls through to 110)', function t() {
	// A 2x2 block with norm 1e-300: every scaled iterate stays below the stopping criterion, so after MAXITS iterations INFO = 1, IFAIL(1) = 1 (JS: IFAIL[0] = 0, 0-based), and the Fortran still normalizes the last iterate.
	const Z = new Complex128Array( 4 );
	const zv = reinterpret( Z, 0 );
	const IFAIL = new Int32Array( 1 );
	const info = zstein( 2, new Float64Array( [ 0.0, 0.0 ] ), 1, 0, new Float64Array( [ 1e-300 ] ), 1, 0, 1, new Float64Array( [ 0.0 ] ), 1, 0, new Int32Array( [ 0 ] ), 1, 0, new Int32Array( [ 1 ] ), 1, 0, Z, 1, 2, 0, new Float64Array( 10 ), 1, 0, new Int32Array( 2 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 1, 'info' );
	assert.equal( IFAIL[ 0 ], 0, 'IFAIL' );
	assert.equal( zv[ 1 ], 0.0, 'imag part 0' );
	assert.equal( zv[ 3 ], 0.0, 'imag part 0' );
	assert.ok( Math.abs( Math.hypot( zv[ 0 ], zv[ 2 ] ) - 1.0 ) <= 1e-15, 'unit 2-norm: ' + Math.hypot( zv[ 0 ], zv[ 2 ] ) );
});


// PROPERTY TESTS //

/**
* Computes eigenvalues (ORDER = 'block') with dstebz and the corresponding complex eigenvectors with zstein, and asserts that each pair satisfies `T*z = lambda*z` and that the eigenvectors are orthonormal (`Z^H*Z = I`, with zero imaginary parts).
*
* @private
* @param {Array<number>} dv - diagonal
* @param {Array<number>} ev - off-diagonal
* @returns {Object} result
*/
function eigenpairs( dv, ev ) {
	const N = dv.length;
	const d = new Float64Array( dv );
	const e = new Float64Array( Math.max( ev.length, 1 ) );
	const nsplit = new Int32Array( 1 );
	const IBLOCK = new Int32Array( N );
	const ISPLIT = new Int32Array( N );
	const IFAIL = new Int32Array( N );
	const Mout = new Int32Array( 1 );
	const w = new Float64Array( N );
	const Z = new Complex128Array( N * N );
	const zv = reinterpret( Z, 0 );
	let tnorm;
	let info;
	let res;
	let M;
	let s;
	let i;
	let j;
	for ( i = 0; i < ev.length; i++ ) {
		e[ i ] = ev[ i ];
	}
	info = dstebz( 'all', 'block', N, 0.0, 0.0, 1, N, 0.0, d, 1, 0, e, 1, 0, Mout, nsplit, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, new Float64Array( 4 * N ), 1, 0, new Int32Array( 3 * N ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'dstebz info' );
	M = Mout[ 0 ];
	assert.equal( M, N, 'M' );
	info = zstein( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, new Float64Array( 5 * N ), 1, 0, new Int32Array( N ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'zstein info' );
	assert.deepEqual( Array.from( IFAIL ), new Array( N ).fill( -1 ), 'IFAIL' );
	tnorm = 0.0;
	for ( i = 0; i < N; i++ ) {
		tnorm = Math.max( tnorm, Math.abs( dv[ i ] ) + ( ( i > 0 ) ? Math.abs( ev[ i - 1 ] ) : 0.0 ) + ( ( i < N - 1 ) ? Math.abs( ev[ i ] ) : 0.0 ) ); // eslint-disable-line max-len
	}
	for ( j = 0; j < M; j++ ) {
		res = 0.0;
		for ( i = 0; i < N; i++ ) {
			assert.equal( zv[ ( 2 * ( ( j * N ) + i ) ) + 1 ], 0.0, 'imaginary part' );
			s = ( dv[ i ] - w[ j ] ) * zv[ 2 * ( ( j * N ) + i ) ];
			if ( i > 0 ) {
				s += ev[ i - 1 ] * zv[ 2 * ( ( j * N ) + i - 1 ) ];
			}
			if ( i < N - 1 ) {
				s += ev[ i ] * zv[ 2 * ( ( j * N ) + i + 1 ) ];
			}
			res = Math.max( res, Math.abs( s ) );
		}
		assert.ok( res <= 100.0 * N * 2.22e-16 * tnorm, 'residual of pair ' + j + ': ' + res );
	}
	checkOrthogonalityComplex( zv, N, M, 1e-12 );
	return {
		'w': w,
		'zv': zv,
		'IBLOCK': IBLOCK
	};
}

test( 'zstein: returns -6 when IBLOCK is not nondecreasing', function t() {
	const IFAIL = new Int32Array( [ 7, 7 ] );
	const info = zstein( 3, new Float64Array( [ 1.0, 2.0, 3.0 ] ), 1, 0, new Float64Array( [ 0.0, 1.0 ] ), 1, 0, 2, new Float64Array( [ 1.0, 2.0 ] ), 1, 0, new Int32Array( [ 1, 0 ] ), 1, 0, new Int32Array( [ 0, 2 ] ), 1, 0, new Complex128Array( 6 ), 1, 3, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, -6, 'info' );
	assert.deepEqual( Array.from( IFAIL ), [ -1, -1 ], 'IFAIL is initialized (to -1) before the check' );
});

test( 'zstein: returns -5 when eigenvalues within a block are decreasing', function t() {
	const info = zstein( 3, new Float64Array( [ 1.0, 2.0, 3.0 ] ), 1, 0, new Float64Array( [ 1.0, 1.0 ] ), 1, 0, 2, new Float64Array( [ 2.0, 1.0 ] ), 1, 0, new Int32Array( [ 0, 0 ] ), 1, 0, new Int32Array( [ 2 ] ), 1, 0, new Complex128Array( 6 ), 1, 3, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0, new Int32Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, -5, 'info' );
});

test( 'zstein: singleton blocks yield unit vectors', function t() {
	// Blocks {1}, {2,3}, {4}, {5}.
	const r = eigenpairs( [ 1.0, 2.0, 2.0, 3.0, -1.0 ], [ 0.0, 1.0, 0.0, 0.0 ] );
	assert.deepEqual( Array.from( r.IBLOCK ), [ 0, 1, 1, 2, 3 ], 'IBLOCK' );
	assert.equal( r.w[ 0 ], 1.0, 'w[0]' );
	assert.equal( Math.abs( r.zv[ 0 ] ), 1.0, 'Z(1,1)' );
	assert.equal( Math.abs( r.zv[ 2 * ( ( 3 * 5 ) + 3 ) ] ), 1.0, 'Z(4,4)' );
	assert.equal( Math.abs( r.zv[ 2 * ( ( 4 * 5 ) + 4 ) ] ), 1.0, 'Z(5,5)' );
});

test( 'zstein: nearly coincident eigenvalues are perturbed and reorthogonalized', function t() {
	// Two copies of the Wilkinson matrix W7+ coupled by an off-diagonal
	// Entry just above the splitting threshold: each eigenvalue of W7+
	// Appears twice, separated by far less than 10*eps*|lambda|.
	const w7 = [ 3.0, 2.0, 1.0, 0.0, 1.0, 2.0, 3.0 ];
	const dv = w7.concat( w7 );
	const ev = [ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0e-14, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 ];
	const r = eigenpairs( dv, ev );
	assert.deepEqual( Array.from( r.IBLOCK ), new Array( 14 ).fill( 0 ), 'one block' );
});

test( 'zstein: tight cluster in a single block (Gram-Schmidt against the cluster)', function t() {
	// Wilkinson W21+: its largest eigenvalues come in pairs agreeing to
	// About 1e-14 (closer than ORTOL), so later vectors are orthogonalized.
	const dv = [];
	const ev = [];
	let i;
	for ( i = 0; i < 21; i++ ) {
		dv.push( Math.abs( 10 - i ) );
		if ( i < 20 ) {
			ev.push( 1.0 );
		}
	}
	eigenpairs( dv, ev );
});

/**
* Runs zstein on one block of order 4 with approximate eigenvalues and compares with the reference fixture.
*
* @private
* @param {Object} tc - fixture
* @param {Array} d - diagonal
* @param {Array} e - off-diagonal
* @param {Array} w - approximate eigenvalues
*/
function runApproxShifts( tc, d, e, w ) {
	const N = d.length;
	const M = w.length;
	const Z = new Complex128Array( N * M );
	const zv = reinterpret( Z, 0 );
	const IFAIL = new Int32Array( M );
	const info = zstein( N, new Float64Array( d ), 1, 0, new Float64Array( e ), 1, 0, M, new Float64Array( w ), 1, 0, new Int32Array( M ), 1, 0, new Int32Array( [ N - 1 ] ), 1, 0, Z, 1, N, 0, new Float64Array( 5 * N ), 1, 0, new Int32Array( N ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	let i;
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( Array.from( IFAIL ), ifail0( tc.ifail ), 'ifail' );
	for ( i = 0; i < 2 * N * M; i++ ) {
		assertClose( zv[ i ], tc.Z[ i ], 1e-12, 'Z[' + i + ']' );
	}
}

test( 'zstein: approximate shifts, last row dominates the reorthogonalization criterion (ticket 0058)', function t() {
	runApproxShifts( approx_shifts_last_row_dominant, [ 1e-3, 1e-3, 1e-3, 1.0 ], [ 1e-3, 1e-3, 1e-3 ], [ 7e-4, 1.3e-3 ] ); // eslint-disable-line max-len
});

test( 'zstein: approximate shifts, an interior row dominates the reorthogonalization criterion (ticket 0058)', function t() {
	runApproxShifts( approx_shifts_interior_row_dominant, [ 0.0, 1.0, 0.0, 1.5e-3 ], [ 1.0, 1e-3, 1e-3 ], [ -0.618, -4e-4, 1.1e-3, 1.618 ] ); // eslint-disable-line max-len
});


test( 'zstein: IFAIL is 0-based with -1 for none (reference fixture: IFAIL = 2 0)', function t() {
	// Block 1 is row 0; block 2 is rows 1-2 with norm 1e-300, so inverse iteration fails for eigenvector 1 (0-based).
	const tc = ifail_second_vector;
	const IFAIL = new Int32Array( [ 7, 7 ] );
	const Z = new Complex128Array( 6 );
	const info = zstein( 3, new Float64Array( [ 1.0, 0.0, 0.0 ] ), 1, 0, new Float64Array( [ 0.0, 1e-300 ] ), 1, 0, 2, new Float64Array( [ 1.0, 0.0 ] ), 1, 0, new Int32Array( [ 0, 1 ] ), 1, 0, new Int32Array( [ 0, 2 ] ), 1, 0, Z, 1, 3, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( tc.ifail, [ 2, 0 ], 'reference IFAIL' );
	assert.deepEqual( Array.from( IFAIL ), [ 1, -1 ], 'IFAIL' );
	assert.deepEqual( Array.from( IFAIL ), ifail0( tc.ifail ), 'IFAIL vs fixture' );
});
