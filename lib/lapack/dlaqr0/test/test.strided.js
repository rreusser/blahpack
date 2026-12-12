

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqr0 from './../lib/strided.js';
import dlaqr4 from './../../dlaqr4/lib/strided.js';
import ilaenv from './../../ilaenv/lib/base.js';
import dlahqr from './../../dlahqr/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import n_eq_0 from './fixtures/n_eq_0.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import n_eq_2 from './fixtures/n_eq_2.json' with { type: 'json' };
import hess_6x6 from './fixtures/hess_6x6.json' with { type: 'json' };
import hess_6x6_eigonly from './fixtures/hess_6x6_eigonly.json' with { type: 'json' };
import ilo_eq_ihi from './fixtures/ilo_eq_ihi.json' with { type: 'json' };
import hess_15x15 from './fixtures/hess_15x15.json' with { type: 'json' };
import hess_16x16 from './fixtures/hess_16x16.json' with { type: 'json' };
import hess_20x20 from './fixtures/hess_20x20.json' with { type: 'json' };
import hess_80x80 from './fixtures/hess_80x80.json' with { type: 'json' };
import hess_80x80_eigonly from './fixtures/hess_80x80_eigonly.json' with { type: 'json' };
import hess_40x40_complex from './fixtures/hess_40x40_complex.json' with { type: 'json' };
import partial_block from './fixtures/partial_block.json' with { type: 'json' };
import equal_subdiag_20 from './fixtures/equal_subdiag_20.json' with { type: 'json' };
import complex2x2_lwork3 from './fixtures/complex2x2_lwork3.json' with { type: 'json' };
import tie2x2_lwork3 from './fixtures/tie2x2_lwork3.json' with { type: 'json' };
import real2x2_ihi15_lwork3 from './fixtures/real2x2_ihi15_lwork3.json' with { type: 'json' };
import ilaenv_ns16_n100 from './fixtures/ilaenv_ns16_n100.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Sort eigenvalues by real part, then imaginary part, for comparison.
*/
function sortedEigs( wr, wi ) {
	const eigs = [];
	let i;
	for ( i = 0; i < wr.length; i++ ) {
		eigs.push( { re: wr[ i ], im: wi[ i ] } );
	}
	eigs.sort( function cmp( a, b ) {
		if ( a.re !== b.re ) {
			return a.re - b.re;
		}
		return a.im - b.im;
	});
	return eigs;
}

function assertEigenvaluesClose( wrActual, wiActual, wrExpected, wiExpected, tol, msg ) {
	const actual = sortedEigs( wrActual, wiActual );
	const expected = sortedEigs( wrExpected, wiExpected );
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ].re, expected[ i ].re, tol, msg + '.re[' + i + ']' );
		assertClose( actual[ i ].im, expected[ i ].im, tol, msg + '.im[' + i + ']' );
	}
}

/**
* Build a column-major N x N matrix from a flat array (Fortran order with LDH=MAXN).
* For our tests we use LDH = N (dense).
*/
function buildHessenberg( N, initFn ) {
	const H = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			H[ i + j * N ] = initFn( i + 1, j + 1 );
		}
	}
	return H;
}

function identity( N ) {
	const Z = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Z[ i + i * N ] = 1.0;
	}
	return Z;
}

function extractEigs( WR, WI, N, offset ) {
	const wr = [];
	const wi = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		wr.push( WR[ offset + i ] );
		wi.push( WI[ offset + i ] );
	}
	return { wr: wr, wi: wi };
}

/**
* Upper triangular N x N matrix with H(i,j) = 1/(i+j) (1-based), column-major, as `fill_triu` in test/fortran/test_dlaqr0.f90.
*/
function triu( N ) {
	return buildHessenberg( N, function init( i, j ) {
		return ( j >= i ) ? 1.0 / ( i + j ) : 0.0;
	});
}

/**
* Runs `fcn` (the dlaqr0 signature) with WANTT and WANTZ, Z = I, ILOZ = 1, IHIZ = N and LWORK = `lwork`, as `run_case` in test/fortran/test_dlaqr0.f90.
*/
function runCase( fcn, N, ilo, ihi, lwork, H ) {
	const Z = identity( N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const info = fcn( true, true, N, ilo, ihi, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, new Float64Array( lwork ), 1, 0 );
	return {
		'info': info,
		'wr': Array.from( WR ),
		'wi': Array.from( WI ),
		'H': Array.from( H ),
		'Z': Array.from( Z )
	};
}

/**
* Asserts a `runCase` result equals a fixture of the reference, bit for bit (+0 and -0 equal). Fields absent from the fixture are not compared.
*/
function assertMatchesReference( out, tc, msg ) {
	const keys = [ 'wr', 'wi', 'H', 'Z' ];
	let k;
	let i;
	assert.strictEqual( out.info, tc.info, msg + ': info' );
	for ( k = 0; k < keys.length; k++ ) {
		if ( tc[ keys[ k ] ] === void 0 ) {
			continue;
		}
		assert.strictEqual( out[ keys[ k ] ].length, tc[ keys[ k ] ].length, msg + ': ' + keys[ k ] + ' length' );
		for ( i = 0; i < tc[ keys[ k ] ].length; i++ ) {
			assert.ok( out[ keys[ k ] ][ i ] === tc[ keys[ k ] ][ i ], msg + ': ' + keys[ k ] + '[' + i + '] = ' + out[ keys[ k ] ][ i ] + ', expected ' + tc[ keys[ k ] ][ i ] );
		}
	}
}

/**
* Asserts that two spectra agree as multisets: each expected eigenvalue matches a distinct actual one within `tol`.
*
* @private
* @param {Array<Array<number>>} actual - list of [re, im] pairs
* @param {Array<Array<number>>} expected - list of [re, im] pairs
* @param {number} tol - absolute tolerance
* @param {string} msg - message prefix
*/
function assertSameEigenvalues( actual, expected, tol, msg ) {
	const used = [];
	let best;
	let bd;
	let d;
	let i;
	let j;
	assert.strictEqual( actual.length, expected.length, msg + ': count' );
	for ( i = 0; i < expected.length; i++ ) {
		best = -1;
		bd = Infinity;
		for ( j = 0; j < actual.length; j++ ) {
			d = Math.hypot( actual[ j ][ 0 ] - expected[ i ][ 0 ], actual[ j ][ 1 ] - expected[ i ][ 1 ] );
			if ( !used[ j ] && d < bd ) {
				bd = d;
				best = j;
			}
		}
		assert.ok( bd <= tol, msg + ': eigenvalue ' + expected[ i ] + ' unmatched (distance ' + bd + ')' );
		used[ best ] = true;
	}
}

/**
* Zips real and imaginary parts into a list of pairs.
*
* @private
* @param {Collection} re - real parts
* @param {Collection} im - imaginary parts
* @param {NonNegativeInteger} from - first index
* @param {NonNegativeInteger} to - one past the last index
* @returns {Array<Array<number>>} pairs
*/
function pairs( re, im, from, to ) {
	const out = [];
	let i;
	for ( i = from; i < to; i++ ) {
		out.push( [ re[ i ], im[ i ] ] );
	}
	return out;
}

/**
* Upper Hessenberg N x N matrix of tests 11 and 12 of test/fortran/test_dlaqr0.f90 (1-based): H(i,i) = i + 5*mod(3i,7), H(i+1,i) = 0.5, H(i,j) = 0.15/(j-i) for i < j <= i+3; column-major.
*/
function hess80( N ) {
	return buildHessenberg( N, function init( i, j ) {
		if ( i === j ) {
			return i + ( 5.0 * ( ( i * 3 ) % 7 ) );
		}
		if ( i === j + 1 ) {
			return 0.5;
		}
		if ( j > i && j <= i + 3 ) {
			return 0.15 / ( j - i );
		}
		return 0.0;
	});
}

/**
* Asserts WR and WI against a reference fixture: unsorted and bit for bit in the reference-exact mode, the spectrum otherwise (ticket 0133).
*/
function assertReferenceSpectrum( WR, WI, tc, N ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( WR ), tc.wr, 'wr' );
		assert.deepStrictEqual( Array.from( WI ), tc.wi, 'wi' );
		return;
	}
	const tol = 1e-11 * Math.max( ...tc.wr.map( Math.abs ) );
	assertSameEigenvalues( pairs( WR, WI, 0, N ), pairs( tc.wr, tc.wi, 0, N ), tol, 'eigenvalues' );
}

function equalSubdiag20() {
	return buildHessenberg( 20, function init( i, j ) {
		if ( j >= i ) {
			return 1.0 / ( i + j );
		}
		return ( i === j + 1 ) ? 1.0 : 0.0;
	});
}

function complex2x2() {
	const H = triu( 16 );
	H[ 14 + ( 14 * 16 ) ] = 1.0;
	H[ 14 + ( 15 * 16 ) ] = 2.0;
	H[ 15 + ( 14 * 16 ) ] = -3.0;
	H[ 15 + ( 15 * 16 ) ] = 4.0;
	return H;
}

function tie2x2() {
	const H = triu( 16 );
	H[ 14 + ( 14 * 16 ) ] = 0.0;
	H[ 14 + ( 15 * 16 ) ] = 1.0;
	H[ 15 + ( 14 * 16 ) ] = 1.0;
	H[ 15 + ( 15 * 16 ) ] = 0.0;
	return H;
}

function real2x2ihi15() {
	const H = triu( 16 );
	H[ 13 + ( 13 * 16 ) ] = 10.0;
	H[ 13 + ( 14 * 16 ) ] = 1.0;
	H[ 14 + ( 13 * 16 ) ] = 1.0;
	H[ 14 + ( 14 * 16 ) ] = 11.0;
	return H;
}


// TESTS //

test( 'dlaqr0: n_eq_0', function t() {
	const tc = n_eq_0;
	const WORK = new Float64Array( 10 );
	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const H = new Float64Array( 1 );
	const Z = new Float64Array( 1 );

	const info = dlaqr0( true, true, 0, 0, -1, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, 0, -1, Z, 1, 1, 0, WORK, 1, 0, 10 );
	assert.strictEqual( info, tc.info, 'info' );
});

test( 'dlaqr0: n_eq_1', function t() {
	const tc = n_eq_1;
	const WORK = new Float64Array( 10 );
	const WR = new Float64Array( 1 );
	const WI = new Float64Array( 1 );
	const H = new Float64Array( [ 3.5 ] );
	const Z = new Float64Array( [ 1.0 ] );

	const info = dlaqr0( true, true, 1, 0, 0, H, 1, 1, 0, WR, 1, 0, WI, 1, 0, 0, 0, Z, 1, 1, 0, WORK, 1, 0, 10 );
	assert.equal( info, tc.info, 'info' );
	assertClose( WR[ 0 ], tc.wr1, 1e-14, 'wr1' );
	assertClose( WI[ 0 ], tc.wi1, 1e-14, 'wi1' );
	assertClose( H[ 0 ], tc.h11, 1e-14, 'h11' );
});

test( 'dlaqr0: n_eq_2', function t() {
	const tc = n_eq_2;
	const N = 2;
	const WORK = new Float64Array( 20 );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const H = new Float64Array( [ 1.0, 3.0, 2.0, 4.0 ] ); // column-major
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, 1, Z, 1, N, 0, WORK, 1, 0, 20 );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-12, 'eigenvalues' );
});

test( 'dlaqr0: hess_6x6', function t() {
	const tc = hess_6x6;
	const N = 6;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	let i;

	// Fortran: H(i,j) = 1/(i+j) for j >= i-1, then H(i,i-1) = 0.5 for i=2..N
	const H = buildHessenberg( N, function init( i, j ) {
		if ( j >= i - 1 ) {
			return 1.0 / ( i + j );
		}
		return 0.0;
	});
	// Override subdiagonal with 0.5
	for ( i = 2; i <= N; i++ ) {
		H[ ( i - 1 ) + ( i - 2 ) * N ] = 0.5;
	}
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-10, 'eigenvalues' );
});

test( 'dlaqr0: hess_6x6_eigonly', function t() {
	const tc = hess_6x6_eigonly;
	const N = 6;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( 1 );
	let i;

	const H = buildHessenberg( N, function init( i, j ) {
		if ( j >= i - 1 ) {
			return 1.0 / ( i + j );
		}
		return 0.0;
	});
	for ( i = 2; i <= N; i++ ) {
		H[ ( i - 1 ) + ( i - 2 ) * N ] = 0.5;
	}

	const info = dlaqr0( false, false, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, 0, Z, 1, 1, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-10, 'eigenvalues' );
});

test( 'dlaqr0: ilo_eq_ihi', function t() {
	const tc = ilo_eq_ihi;
	const N = 4;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );

	const H = new Float64Array( N * N );
	H[ 0 + 0 * N ] = 1.0;
	H[ 1 + 1 * N ] = 2.0;
	H[ 2 + 2 * N ] = 3.0;
	H[ 3 + 3 * N ] = 4.0;
	H[ 0 + 1 * N ] = 0.5;
	H[ 1 + 2 * N ] = 0.5;
	H[ 2 + 3 * N ] = 0.5;
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 1, 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, 3, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	// For ILO=IHI, eigenvalue at position ILO is just H(ILO,ILO)
	assertClose( WR[ 1 ], 2.0, 1e-14, 'wr[ilo]' );
	assertClose( WI[ 1 ], 0.0, 1e-14, 'wi[ilo]' );
});

test( 'dlaqr0: hess_15x15', function t() {
	const tc = hess_15x15;
	const N = 15;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );

	const H = buildHessenberg( N, function init( i, j ) {
		if ( i === j ) {
			return i * 2.0;
		}
		if ( j === i + 1 ) {
			return 1.0;
		}
		if ( j === i - 1 ) {
			return 0.3;
		}
		if ( j > i + 1 ) {
			return 0.1 / ( j - i );
		}
		return 0.0;
	});
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-8, 'eigenvalues' );
});

test( 'dlaqr0: hess_16x16', function t() {
	const tc = hess_16x16;
	const N = 16;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );

	const H = buildHessenberg( N, function init( i, j ) {
		if ( i === j ) {
			return i * 3.0;
		}
		if ( j === i + 1 ) {
			return 2.0;
		}
		if ( j === i - 1 ) {
			return 1.0;
		}
		if ( j > i + 1 ) {
			return 0.05 / ( j - i );
		}
		return 0.0;
	});
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-8, 'eigenvalues' );
});

test( 'dlaqr0: hess_20x20', function t() {
	const tc = hess_20x20;
	const N = 20;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );

	const H = buildHessenberg( N, function init( i, j ) {
		if ( i === j ) {
			return i * 2.5 + 0.1 * ( ( i * 7 ) % 11 );
		}
		if ( j === i + 1 ) {
			return 1.5;
		}
		if ( j === i - 1 ) {
			return 0.8;
		}
		if ( j > i + 1 ) {
			return 0.02 / ( j - i );
		}
		return 0.0;
	});
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	const eigs = extractEigs( WR, WI, N, 0 );
	// Loosen tolerance: different ILAENV parameters lead to different iteration
	// paths, but eigenvalues should agree to ~1e-4 or better
	assertEigenvaluesClose( eigs.wr, eigs.wi, tc.wr, tc.wi, 1e-4, 'eigenvalues' );
});

// At N = 80 (above NMIN = 75) the multishift path runs, and the ORDER of the
// eigenvalues follows a near-tied deflation decision that a one-ulp change
// flips: in the default mode dnrm2 keeps its own summation order (ticket
// 0133), which differs from the reference's by one ulp, and the order of the
// eigenvalues in two deflation windows differs from the reference's. So the
// default mode compares the spectrum, with a relative tolerance (CONVENTIONS
// T1); the reference-exact mode, with the reference-order dnrm2, matches WR
// and WI unsorted, bit for bit.
test( 'dlaqr0: hess_80x80', function t() {
	const tc = hess_80x80;
	const N = 80;
	const WORK = new Float64Array( 100000 );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const H = hess80( N );
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 100000 );
	assert.strictEqual( info, tc.info, 'info' );
	assertReferenceSpectrum( WR, WI, tc, N );
});

// Same matrix and same caveat as hess_80x80 (ticket 0133).
test( 'dlaqr0: hess_80x80_eigonly', function t() {
	const tc = hess_80x80_eigonly;
	const N = 80;
	const WORK = new Float64Array( 100000 );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	const Z = new Float64Array( 1 );
	const H = hess80( N );

	const info = dlaqr0( false, false, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, 0, Z, 1, 1, 0, WORK, 1, 0, 100000 );
	assert.strictEqual( info, tc.info, 'info' );
	assertReferenceSpectrum( WR, WI, tc, N );
});

test( 'dlaqr0: hess_40x40_complex', function t() {
	const tc = hess_40x40_complex;
	const N = 40;
	const WORK = new Float64Array( 100000 );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );
	let hasComplex;
	let i;

	// As test 13 of test/fortran/test_dlaqr0.f90: H(i,i) = 3*mod(i,5)+1, H(i+1,i) = 2, H(i,j) = 0.5/(j-i) for i < j <= i+4 (1-based):
	const H = buildHessenberg( N, function init( i, j ) {
		if ( i === j ) {
			return ( ( i % 5 ) * 3.0 ) + 1.0;
		}
		if ( j === i - 1 ) {
			return 2.0;
		}
		if ( j > i && j <= i + 4 ) {
			return 0.5 / ( j - i );
		}
		return 0.0;
	});
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0, 100000 );
	assert.strictEqual( info, tc.info, 'info' );

	// The reference matches bit for bit, in the reference's order:
	assert.strictEqual( tc.wr.length, N, 'wr length' );
	assert.strictEqual( tc.wi.length, N, 'wi length' );
	hasComplex = false;
	for ( i = 0; i < N; i++ ) {
		assert.ok( WR[ i ] === tc.wr[ i ], 'wr[' + i + '] = ' + WR[ i ] + ', expected ' + tc.wr[ i ] );
		assert.ok( WI[ i ] === tc.wi[ i ], 'wi[' + i + '] = ' + WI[ i ] + ', expected ' + tc.wi[ i ] );
		if ( WI[ i ] !== 0.0 ) {
			hasComplex = true;
		}
	}
	assert.ok( hasComplex, 'has complex conjugate pairs' );
});

test( 'dlaqr0: partial_block', function t() {
	const tc = partial_block;
	const N = 10;
	const WORK = new Float64Array( 10 * N );
	const WR = new Float64Array( N );
	const WI = new Float64Array( N );

	const H = new Float64Array( N * N );
	let i;
	// Already-converged diagonal
	H[ 0 + 0 * N ] = 10.0;
	H[ 1 + 1 * N ] = 20.0;
	H[ 8 + 8 * N ] = 90.0;
	H[ 9 + 9 * N ] = 100.0;
	H[ 0 + 1 * N ] = 1.0;
	H[ 8 + 9 * N ] = 1.0;
	// Active block rows 3-8 (0-based: 2-7)
	for ( i = 3; i <= 8; i++ ) {
		H[ ( i - 1 ) + ( i - 1 ) * N ] = i * 5.0;
		if ( i < 8 ) {
			H[ ( i - 1 ) + i * N ] = 2.0;
		}
		if ( i > 3 ) {
			H[ i - 1 + ( i - 2 ) * N ] = 1.0;  // subdiag: H(i, i-1)
		}
	}
	// Upper triangle fill
	H[ 2 + 4 * N ] = 0.3;
	H[ 3 + 5 * N ] = 0.2;
	H[ 4 + 6 * N ] = 0.1;
	// Connections
	H[ 1 + 2 * N ] = 0.5;
	H[ 7 + 8 * N ] = 0.5;
	const Z = identity( N );

	const info = dlaqr0( true, true, N, 2, 7, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, 9, Z, 1, N, 0, WORK, 1, 0, 10 * N );
	assert.equal( info, tc.info, 'info' );
	// Compare eigenvalues in the active range ILO:IHI (1-based 3:8 = 0-based 2:7)
	const wrActive = [];
	const wiActive = [];
	const wrExpActive = [];
	const wiExpActive = [];
	for ( i = 2; i < 8; i++ ) {
		wrActive.push( WR[ i ] );
		wiActive.push( WI[ i ] );
		wrExpActive.push( tc.wr[ i ] );
		wiExpActive.push( tc.wi[ i ] );
	}
	assertEigenvaluesClose( wrActive, wiActive, wrExpActive, wiExpActive, 1e-8, 'eigenvalues' );
});

test( 'dlaqr0: pre-split matrix (H(ks,ks-1)=0) is processed as two independent blocks', function t() {
	// With an exact zero at H(ks,ks-1), the reference algorithm locates the active block as KTOP = ks (Fortran `GO TO 20` skips `K = ILO`), so a single call over 1:N must equal the bottom block solved alone (ilo=ks) followed by the top block (ihi=ks-1), bit for bit. This also checks that a converged call with ilo > 1 returns info = 0 (not KBOT = ilo-1).
	const LWORK = 10000;
	const N = 20;
	const ks = 11;
	let info2;
	let info;
	let i;
	let j;

	function build() {
		const H = buildHessenberg( N, function init( r, c ) {
			if ( r > c + 1 ) {
				return 0.0;
			}
			return Math.sin( ( r * 1.7 ) + ( c * 0.3 ) ) + ( ( r === c + 1 ) ? 1.5 : 0.0 );
		});
		H[ ( ks - 1 ) + ( ( ks - 2 ) * N ) ] = 0.0;
		return H;
	}

	// Single call over the whole matrix:
	const H1 = build();
	const Z1 = identity( N );
	const WR1 = new Float64Array( N );
	const WI1 = new Float64Array( N );
	info = dlaqr0( true, true, N, 0, N - 1, H1, 1, N, 0, WR1, 1, 0, WI1, 1, 0, 0, N - 1, Z1, 1, N, 0, new Float64Array( LWORK ), 1, 0, LWORK );
	assert.equal( info, 0, 'info (single call)' );

	// Bottom block alone (ilo > 1), then the top block:
	const H2 = build();
	const Z2 = identity( N );
	const WR2 = new Float64Array( N );
	const WI2 = new Float64Array( N );
	info2 = dlaqr0( true, true, N, ks - 1, N - 1, H2, 1, N, 0, WR2, 1, 0, WI2, 1, 0, 0, N - 1, Z2, 1, N, 0, new Float64Array( LWORK ), 1, 0, LWORK );
	assert.equal( info2, 0, 'info (bottom block, ilo > 1)' );
	info2 = dlaqr0( true, true, N, 0, ks - 2, H2, 1, N, 0, WR2, 1, 0, WI2, 1, 0, 0, N - 1, Z2, 1, N, 0, new Float64Array( LWORK ), 1, 0, LWORK );
	assert.equal( info2, 0, 'info (top block)' );

	assert.equal( H1[ ( ks - 1 ) + ( ( ks - 2 ) * N ) ], 0.0, 'split preserved' );
	for ( i = 0; i < N; i++ ) {
		assert.equal( WR1[ i ], WR2[ i ], 'WR[' + i + ']' );
		assert.equal( WI1[ i ], WI2[ i ], 'WI[' + i + ']' );
		for ( j = 0; j < N; j++ ) {
			// Below the first subdiagonal H is workspace; compare only the Schur form.
			if ( i <= j + 1 ) {
				assert.equal( H1[ i + ( j * N ) ], H2[ i + ( j * N ) ], 'H[' + i + ',' + j + ']' );
			}
			assert.equal( Z1[ i + ( j * N ) ], Z2[ i + ( j * N ) ], 'Z[' + i + ',' + j + ']' );
		}
	}
});

test( 'dlaqr0: matches dlaqr4 bit for bit while every deflation window is at most 12 (shift pairing after the shift sort)', function t() {
	// The reference DLAQR0 and DLAQR4 are the same algorithm apart from the AED routine (DLAQR3 vs DLAQR2), which coincide whenever the deflation window never exceeds the DLAQR3 recursion crossover (12 in this port); ILAENV parameters are identical. With N=24, NWMAX = (N-1)/3 = 7, so both calls must agree exactly. The random-like Hessenberg matrix has mixed real and complex-conjugate eigenvalues, so the AED shift sets returned to the shift-selection code contain both kinds, and the "shuffle shifts into pairs" loop (which runs after the bubble sort whether or not the sort exits early via `GO TO 60`) reorders them.
	const LWORK = 10000;
	const N = 24;
	let info0;
	let info4;
	let ncplx;
	let i;

	function build() {
		return buildHessenberg( N, function init( r, c ) {
			if ( r > c + 1 ) {
				return 0.0;
			}
			return Math.sin( ( r * r * 0.37 ) + ( c * 1.31 ) );
		});
	}

	const H0 = build();
	const Z0 = identity( N );
	const WR0 = new Float64Array( N );
	const WI0 = new Float64Array( N );
	info0 = dlaqr0( true, true, N, 0, N - 1, H0, 1, N, 0, WR0, 1, 0, WI0, 1, 0, 0, N - 1, Z0, 1, N, 0, new Float64Array( LWORK ), 1, 0, LWORK );
	const H4 = build();
	const Z4 = identity( N );
	const WR4 = new Float64Array( N );
	const WI4 = new Float64Array( N );
	info4 = dlaqr4( true, true, N, 0, N - 1, H4, 1, N, 0, WR4, 1, 0, WI4, 1, 0, 0, N - 1, Z4, 1, N, 0, new Float64Array( LWORK ), 1, 0, LWORK );
	assert.equal( info0, 0, 'info (dlaqr0)' );
	assert.equal( info4, 0, 'info (dlaqr4)' );
	ncplx = 0;
	for ( i = 0; i < N; i++ ) {
		if ( WI0[ i ] !== 0.0 ) {
			ncplx += 1;
		}
	}
	assert.ok( ncplx > 0 && ncplx < N, 'mixed real and complex eigenvalues' );
	assert.deepStrictEqual( Array.from( WR0 ), Array.from( WR4 ), 'WR' );
	assert.deepStrictEqual( Array.from( WI0 ), Array.from( WI4 ), 'WI' );
	assert.deepStrictEqual( Array.from( H0 ), Array.from( H4 ), 'H' );
	assert.deepStrictEqual( Array.from( Z0 ), Array.from( Z4 ), 'Z' );
});

test( 'dlaqr0: the reference\'s effective minimum 1 (not its documented max(1,N)) is accepted, and a few elements suffice where the AED window passes 32 (dlaqr3 and its callees adapt, tickets 0100, 0016)', function t() {
	function run( N, WORK ) {
		const H = new Float64Array( N * N );
		const Z = new Float64Array( N * N );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		let info;
		let i;
		for ( i = 1; i < N; i++ ) {
			H[ i + ( ( i - 1 ) * N ) ] = 1.0;
		}
		H[ ( N - 1 ) * N ] = 1.0;
		for ( i = 0; i < N; i++ ) {
			Z[ i + ( i * N ) ] = 1.0;
		}
		info = dlaqr0( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0 );
		return {
			'N': N,
			'info': info,
			're': WR,
			'im': WI,
			'out': [].concat( Array.from( WR ), Array.from( WI ), Array.from( H ), Array.from( Z ) )
		};
	}
	function checkRoots( r, msg ) {
		// The cyclic shift's eigenvalues are the N-th roots of unity, each once:
		const seen = new Uint8Array( r.N );
		let k;
		let i;
		assert.equal( r.info, 0, msg + ': info' );
		for ( i = 0; i < r.N; i++ ) {
			k = ( ( Math.round( Math.atan2( r.im[ i ], r.re[ i ] ) * r.N / ( 2.0 * Math.PI ) ) % r.N ) + r.N ) % r.N;
			assert.ok( Math.abs( r.re[ i ] - Math.cos( 2.0 * Math.PI * k / r.N ) ) <= 1e-10 && Math.abs( r.im[ i ] - Math.sin( 2.0 * Math.PI * k / r.N ) ) <= 1e-10, msg + ': eigenvalue ' + i + ' = ' + r.re[ i ] + ' + ' + r.im[ i ] + 'i' );
			assert.equal( seen[ k ], 0, msg + ': root ' + k + ' found twice' );
			seen[ k ] = 1;
		}
	}

	// Cyclic shift of order 300: AED stalls and the window grows past 32 with more than 32 undeflated shifts, where the JS callees used to block whatever WORK they got (ticket 0096). With the reference's minimum max(1,N) they now shrink NB or go unblocked:
	checkRoots( run( 300, new Float64Array( 300 ) ), 'max(1,N)' ); // on the old code this threw (minimum 33*floor((N-1)/3) + 2080)

	// The reference documents max(1,N) but neither checks nor needs it: it caps the window at LWORK/2 and the shifts at 2*LWORK/3. At LWORK = 4 it converges (as the reference does); on the old code this threw (minimum max(1,N)):
	checkRoots( run( 300, new Float64Array( 4 ) ), 'LWORK = 4' );

	// At LWORK = 1, the effective minimum, it is accepted; with no room for a window or shifts it makes no progress and returns INFO = N, as the reference does:
	assert.strictEqual( run( 300, new Float64Array( 1 ) ).info, 300, 'LWORK = 1: info' );

	// Below it throws:
	assert.throws( function throws() {
		run( 300, new Float64Array( 0 ) );
	}, /WORK array must have at least 1 elements/ );
});

test( 'dlaqr0: equal subdiagonals tie the deflation-window test |H(kwtop,kwtop-1)| > |H(kwtop-1,kwtop-2)|, which keeps NW (reference fixture, bit for bit)', function t() {
	assertMatchesReference( runCase( dlaqr0, 20, 0, 19, 100000, equalSubdiag20() ), equal_subdiag_20, 'equal_subdiag_20' );
});

test( 'dlaqr0: LWORK = 3 on a 2x2 block of complex eigenvalues takes its shifts from the trailing 2x2 and, every KEXSH-th iteration, exceptional shifts with KS = KTOP, until ITMAX (reference fixture, bit for bit)', function t() {
	// NWMAX = LWORK/2 = 1 keeps the deflation window at one row, which never deflates a complex pair; NSMAX = 2*LWORK/3 = 2. Each iteration copies the 2x2 block to H(N-1:N,1:2) for dlahqr; every sixth sets both shifts to H(KBOT,KBOT) (the KS = KTOP case of the exceptional shifts). The reference returns INFO = KBOT = 16 after ITMAX = 300 iterations.
	assertMatchesReference( runCase( dlaqr0, 16, 14, 15, 3, complex2x2() ), complex2x2_lwork3, 'complex2x2_lwork3' );
});

test( 'dlaqr0: two real shifts equally far from H(kbot,kbot) keep WR(kbot-1) (LWORK = 3, block [0 1; 1 0], reference fixture, bit for bit)', function t() {
	assertMatchesReference( runCase( dlaqr0, 16, 14, 15, 3, tie2x2() ), tie2x2_lwork3, 'tie2x2_lwork3' );
});

test( 'dlaqr0: two real shifts keep WR(kbot) when it is nearer H(kbot,kbot), with IHI < N (LWORK = 3, reference fixture, bit for bit)', function t() {
	assertMatchesReference( runCase( dlaqr0, 16, 13, 14, 3, real2x2ihi15() ), real2x2_ihi15_lwork3, 'real2x2_ihi15_lwork3' );
});

test( 'dlaqr0: shifts from a trailing NS x NS submatrix larger than NMIN come from a recursive dlaqr4 call (ILAENV overrides NMIN = 15, NWR = 4, NSR = 16 at N = 100; reference fixture with the same overrides)', async function t() {
	// IPARMQ gives NMIN = 75 and NSR > 75 only from N = 3000 on; test/fortran/test_dlaqr0.f90 overrides the reference ILAENV the same way for NAME = 'DLAQR0' (other callers keep the reference values).
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../ilaenv/lib/base.js': function override( ispec, name, opts, n1, n2, n3, n4 ) {
			if ( ispec === 12 ) {
				return 15;
			}
			if ( ispec === 13 ) {
				return 4;
			}
			if ( ispec === 15 ) {
				return 16;
			}
			return ilaenv( ispec, name, opts, n1, n2, n3, n4 );
		}
	});
	const H = buildHessenberg( 100, function init( i, j ) {
		if ( j >= i - 1 ) {
			return ( ( ( ( i * 7 ) + ( j * 13 ) ) % 17 ) / 8.0 ) - 1.0;
		}
		return 0.0;
	});
	let i;
	for ( i = 2; i <= 100; i++ ) {
		H[ ( i - 1 ) + ( ( i - 2 ) * 100 ) ] = 0.5 + ( ( ( i * 5 ) % 11 ) / 16.0 );
	}
	assertMatchesReference( runCase( mod.default, 100, 0, 99, 100000, H ), ilaenv_ns16_n100, 'ilaenv_ns16_n100' );
});

test( 'dlaqr0: when the shift computation fails with its last row unconverged, the shifts are the eigenvalues of H(kbot-1:kbot,kbot-1:kbot) by dlanv2, which for NS = 2 are what dlahqr computes (stubbed failure, reference fixtures)', async function t() {
	// For NS = 2, dlahqr on the copied 2x2 trailing block calls dlanv2 on the same four entries the fallback reads from H(KBOT-1:KBOT,KBOT-1:KBOT), so a dlahqr that does its work and then reports failure (INFO = NS, so KS + INFO >= KBOT) must leave every output unchanged.
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../dlahqr/lib/base.js': function failing( wantt, wantz, N ) {
			const info = dlahqr.apply( null, arguments );
			return ( !wantt && !wantz && N === 2 ) ? 2 : info;
		}
	});
	assertMatchesReference( runCase( mod.default, 16, 14, 15, 3, complex2x2() ), complex2x2_lwork3, 'complex2x2_lwork3' );
	assertMatchesReference( runCase( mod.default, 16, 14, 15, 3, tie2x2() ), tie2x2_lwork3, 'tie2x2_lwork3' );
	assertMatchesReference( runCase( mod.default, 16, 13, 14, 3, real2x2ihi15() ), real2x2_ihi15_lwork3, 'real2x2_ihi15_lwork3' );
});


test( 'dlaqr0: for N <= NTINY = 15 the Schur vectors are applied to rows ILOZ..IHIZ (0-based) of Z only, as DLAHQR applies them (bit for bit against DLAHQR, ticket 0174)', function t() {
	const N = 12;
	const ilo = 2;
	const ihi = 9;
	const iloz = 1;
	const ihiz = 10;
	let seed = 7;
	let info0;
	let info1;
	let rows;
	let i;
	let j;
	let k;
	function rand() {
		seed = ( Math.imul( seed, 1664525 ) + 1013904223 ) >>> 0;
		return ( ( seed / 4294967296 ) * 2.0 ) - 1.0;
	}
	// Upper Hessenberg, already triangular outside rows and columns ilo..ihi:
	const H0 = new Float64Array( N * N );
	const Z0 = new Float64Array( N * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Z0[ i + ( j * N ) ] = rand();
			if ( i <= j || ( i === j + 1 && i > ilo && i <= ihi ) ) {
				H0[ i + ( j * N ) ] = rand();
			}
		}
	}
	for ( k = 0; k < 2; k++ ) {
		const H = new Float64Array( H0 );
		const Z = new Float64Array( Z0 );
		const WR = new Float64Array( N );
		const WI = new Float64Array( N );
		const He = new Float64Array( H0 );
		const Ze = new Float64Array( Z0 );
		const WRe = new Float64Array( N );
		const WIe = new Float64Array( N );
		info0 = dlaqr0( k === 0, true, N, ilo, ihi, H, 1, N, 0, WR, 1, 0, WI, 1, 0, iloz, ihiz, Z, 1, N, 0, new Float64Array( N * N ), 1, 0 );
		info1 = dlahqr( k === 0, true, N, ilo, ihi, He, 1, N, 0, WRe, 1, 0, WIe, 1, 0, iloz, ihiz, Ze, 1, N, 0 );
		assert.strictEqual( info0, 0, 'info' );
		assert.strictEqual( info0, info1, 'info vs dlahqr' );
		rows = 0;
		for ( i = 0; i < N; i++ ) {
			for ( j = 0; j < N; j++ ) {
				assert.ok( Object.is( H[ i + ( j * N ) ], He[ i + ( j * N ) ] ), 'H(' + i + ',' + j + ')' );
				assert.ok( Object.is( Z[ i + ( j * N ) ], Ze[ i + ( j * N ) ] ), 'Z(' + i + ',' + j + ')' );
				if ( i < iloz || i > ihiz ) {
					assert.strictEqual( Z[ i + ( j * N ) ], Z0[ i + ( j * N ) ], 'Z(' + i + ',' + j + ') outside iloz..ihiz' );
				} else if ( Z[ i + ( j * N ) ] !== Z0[ i + ( j * N ) ] ) {
					rows += 1;
				}
			}
			assert.ok( Object.is( WR[ i ], WRe[ i ] ) && Object.is( WI[ i ], WIe[ i ] ), 'eigenvalue ' + i );
		}
		assert.ok( rows > 0, 'rows iloz..ihiz updated' );
	}
});
