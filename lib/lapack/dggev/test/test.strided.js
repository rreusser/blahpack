
/* eslint-disable max-len, no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import trim from '@stdlib/string/trim/lib/index.js';
import dggev from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = trim( readFileSync( path.join( fixtureDir, 'dggev.jsonl' ), 'utf8' ) ).split( '\n' );
const fixture = lines.map( parse );


// FUNCTIONS //

/**
* Parses a JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed object
*/
function parse( line ) {
	return JSON.parse( line );
}

/**
* Finds a test case by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Asserts two values are close.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	let d;
	if ( expected === 0.0 ) {
		d = Math.abs( actual );
	} else {
		d = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	}
	assert.ok( d <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (err=' + d + ')' );
}

/**
* Asserts arrays are element-wise close.
*
* @private
* @param {Float64Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Compares eigenvector matrices allowing per-column sign flips.
*
* @private
* @param {Float64Array} actual - computed eigenvector matrix (column-major flat)
* @param {Array} expected - expected eigenvector matrix (column-major flat)
* @param {NonNegativeInteger} N - matrix dimension
* @param {Array} alphai - imaginary parts of eigenvalues
* @param {number} tol - tolerance
* @param {string} msg - message prefix
*/
function assertEigenvectorsClose( actual, expected, N, alphai, tol, msg ) {
	let bestErr, posErr, negErr, jc, jr, k, d;

	jc = 0;
	while ( jc < N ) {
		if ( alphai[ jc ] === 0.0 ) {
			// Real eigenvalue: compare column jc, allow sign flip
			posErr = 0.0;
			negErr = 0.0;
			for ( jr = 0; jr < N; jr++ ) {
				k = ( jc * N ) + jr;
				d = Math.abs( actual[ k ] - expected[ k ] );
				posErr = Math.max( posErr, d );
				d = Math.abs( actual[ k ] + expected[ k ] );
				negErr = Math.max( negErr, d );
			}
			bestErr = Math.min( posErr, negErr );
			assert.ok( bestErr <= tol, msg + ' col ' + jc + ': err=' + bestErr );
			jc += 1;
		} else {
			// Complex pair: columns jc and jc+1
			posErr = 0.0;
			negErr = 0.0;
			for ( jr = 0; jr < N; jr++ ) {
				k = ( jc * N ) + jr;
				d = Math.abs( actual[ k ] - expected[ k ] );
				posErr = Math.max( posErr, d );
				d = Math.abs( actual[ k ] + expected[ k ] );
				negErr = Math.max( negErr, d );
				k = ( ( jc + 1 ) * N ) + jr;
				d = Math.abs( actual[ k ] - expected[ k ] );
				posErr = Math.max( posErr, d );
				d = Math.abs( actual[ k ] + expected[ k ] );
				negErr = Math.max( negErr, d );
			}
			bestErr = Math.min( posErr, negErr );
			assert.ok( bestErr <= tol, msg + ' cols ' + jc + '-' + ( jc + 1 ) + ': err=' + bestErr );
			jc += 2;
		}
	}
}

/**
* Maps Fortran jobvl to JS string.
*
* @private
* @param {Object} tc - test case
* @returns {string} JS job string
*/
function jobvlStr( tc ) {
	return ( tc.jobvl === 'V' ) ? 'compute-vectors' : 'no-vectors';
}

/**
* Maps Fortran jobvr to JS string.
*
* @private
* @param {Object} tc - test case
* @returns {string} JS job string
*/
function jobvrStr( tc ) {
	return ( tc.jobvr === 'V' ) ? 'compute-vectors' : 'no-vectors';
}

/**
* Runs a test case from fixtures.
*
* @private
* @param {Object} tc - test case object
*/
function runTest( tc ) {

	const N = tc.n;
	const A = new Float64Array( tc.A );
	const B = new Float64Array( tc.B );
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( Math.max( N * N, 1 ) );
	const VR = new Float64Array( Math.max( N * N, 1 ) );
	const WORK = new Float64Array( Math.max( 1, 8 * N ) );

	const info = dggev( jobvlStr( tc ), jobvrStr( tc ), N, A, 1, N, 0, B, 1, N, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, WORK, 1, 0 );

	assert.equal( info, tc.info, 'info' );
	assertArrayClose( ALPHAR, tc.alphar, 1e-12, 'alphar' );
	assertArrayClose( ALPHAI, tc.alphai, 1e-12, 'alphai' );
	assertArrayClose( BETA, tc.beta, 1e-12, 'beta' );

	if ( tc.VL ) {
		assertEigenvectorsClose( VL, tc.VL, N, tc.alphai, 1e-10, 'VL' );
	}
	if ( tc.VR ) {
		assertEigenvectorsClose( VR, tc.VR, N, tc.alphai, 1e-10, 'VR' );
	}
}


// TESTS //

test( 'dggev (strided): 2x2 diagonal, eigenvalues only', function t() {
	runTest( findCase( '2x2_diag_eig_only' ) );
});

test( 'dggev (strided): 2x2 with both eigenvectors', function t() {
	runTest( findCase( '2x2_both_vectors' ) );
});

test( 'dggev (strided): 3x3 general with right eigenvectors only', function t() {
	runTest( findCase( '3x3_right_only' ) );
});

test( 'dggev (strided): 3x3 with left eigenvectors only', function t() {
	runTest( findCase( '3x3_left_only' ) );
});

test( 'dggev (strided): 4x4 complex conjugate pairs, both eigenvectors', function t() {
	runTest( findCase( '4x4_complex_both' ) );
});

test( 'dggev (strided): 4x4 general nonsymmetric, both eigenvectors', function t() {
	runTest( findCase( '4x4_general_both' ) );
});

test( 'dggev (strided): 1x1 trivial case', function t() {
	runTest( findCase( '1x1_trivial' ) );
});

test( 'dggev (strided): N=0 returns 0', function t() {
	const ALPHAR = new Float64Array( 1 );
	const ALPHAI = new Float64Array( 1 );
	const BETA = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const VL = new Float64Array( 1 );
	const VR = new Float64Array( 1 );
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );

	const info = dggev( 'no-vectors', 'no-vectors', 0, A, 1, 1, 0, B, 1, 1, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dggev (strided): handles very small matrix entries (scaling path)', function t() {

	const N = 2;
	const scale = 1e-200;

	// Column-major: A = scale * [[2,0],[0,3]], B = scale * [[1,0],[0,1]]
	const A = new Float64Array( [ 2 * scale, 0, 0, 3 * scale ] );
	const B = new Float64Array( [ scale, 0, 0, scale ] );
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const WORK = new Float64Array( Math.max( 1, 8 * N ) );

	const info = dggev( 'compute-vectors', 'compute-vectors', N, A, 1, N, 0, B, 1, N, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );

	// Eigenvalues should be 2 and 3 (ratios alphar/beta)
	assertClose( ALPHAR[ 0 ] / BETA[ 0 ], 2.0, 1e-10, 'eigenvalue 0' );
	assertClose( ALPHAR[ 1 ] / BETA[ 1 ], 3.0, 1e-10, 'eigenvalue 1' );
});

test( 'dggev (strided): handles very large matrix entries (scaling path)', function t() {

	const N = 2;
	const scale = 1e200;
	const A = new Float64Array( [ 2 * scale, 0, 0, 3 * scale ] );
	const B = new Float64Array( [ scale, 0, 0, scale ] );
	const ALPHAR = new Float64Array( N );
	const ALPHAI = new Float64Array( N );
	const BETA = new Float64Array( N );
	const VL = new Float64Array( N * N );
	const VR = new Float64Array( N * N );
	const WORK = new Float64Array( Math.max( 1, 8 * N ) );

	const info = dggev( 'no-vectors', 'no-vectors', N, A, 1, N, 0, B, 1, N, 0, ALPHAR, 1, 0, ALPHAI, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, WORK, 1, 0 );
	assert.equal( info, 0, 'info' );

	// Eigenvalues should be 2 and 3
	assertClose( ALPHAR[ 0 ] / BETA[ 0 ], 2.0, 1e-10, 'eigenvalue 0' );
	assertClose( ALPHAR[ 1 ] / BETA[ 1 ], 3.0, 1e-10, 'eigenvalue 1' );
});

test( 'dggev (strided): throws on invalid jobvl', function t() {
	assert.throws( function badJobvl() {
		dggev( 'bad', 'no-vectors', 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0 );
	}, /invalid argument/ );
});

test( 'dggev (strided): throws on invalid jobvr', function t() {
	assert.throws( function badJobvr() {
		dggev( 'no-vectors', 'bad', 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0 );
	}, /invalid argument/ );
});

test( 'dggev (strided): throws on negative N', function t() {
	assert.throws( function badN() {
		dggev( 'no-vectors', 'no-vectors', -1, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 16 ), 1, 0 );
	}, /invalid argument/ );
});

test( 'dggev (strided): throws on insufficient WORK length', function t() {
	assert.throws( function badWork() {
		dggev( 'no-vectors', 'no-vectors', 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 1 ), 1, 0 );
	}, /invalid argument/ );
});

test( 'dggev (strided): N=40 (> NB=32) with the reference minimum WORK (8*N) matches an optimal WORK; one element less throws', function t() {
	const N = 40;
	const minWork = 8 * N;
	const optWork = ( 7 * N ) + ( N * 32 ) + 4160;
	const A0 = new Float64Array( N * N );
	const B0 = new Float64Array( N * N );
	let seed = 2024;
	let i;
	for ( i = 0; i < N * N; i++ ) {
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		A0[ i ] = ( seed / 2147483648 ) - 0.5;
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		B0[ i ] = ( seed / 2147483648 ) - 0.5;
	}
	const runs = [ minWork, optWork ].map( function run( lwork ) {
		const out = {
			'ALPHAR': new Float64Array( N ),
			'ALPHAI': new Float64Array( N ),
			'BETA': new Float64Array( N )
		};
		out.info = dggev( 'compute-vectors', 'compute-vectors', N, new Float64Array( A0 ), 1, N, 0, new Float64Array( B0 ), 1, N, 0, out.ALPHAR, 1, 0, out.ALPHAI, 1, 0, out.BETA, 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( lwork ), 1, 0 );
		return out;
	});
	assert.equal( runs[ 0 ].info, 0, 'info' );
	assert.equal( runs[ 1 ].info, 0, 'info' );
	for ( i = 0; i < N; i++ ) {
		assertClose( runs[ 0 ].ALPHAR[ i ] / runs[ 0 ].BETA[ i ], runs[ 1 ].ALPHAR[ i ] / runs[ 1 ].BETA[ i ], 1e-8, 'alphar/beta[' + i + ']' );
		assertClose( runs[ 0 ].ALPHAI[ i ] / runs[ 0 ].BETA[ i ], runs[ 1 ].ALPHAI[ i ] / runs[ 1 ].BETA[ i ], 1e-8, 'alphai/beta[' + i + ']' );
	}
	assert.throws( function bad() {
		dggev( 'compute-vectors', 'compute-vectors', N, new Float64Array( A0 ), 1, N, 0, new Float64Array( B0 ), 1, N, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N ), 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( minWork - 1 ), 1, 0 );
	}, RangeError );
});


// PROPERTY HELPERS (balancing permutations, no-vectors Hessenberg path) //

/**
* Returns a deterministic pseudo-random generator on [-0.5, 0.5).
*
* @private
* @param {integer} seed - seed
* @returns {Function} generator
*/
function lcg( seed ) {
	let s = seed;
	return function rand() {
		s = ( ( s * 1103515245 ) + 12345 ) % 2147483648;
		return ( s / 2147483648 ) - 0.5;
	};
}

/**
* Builds a column-major pair (A, B) that balancing permutes: row `ri` of both is zero off the diagonal and column `ci` of both is zero off the diagonal (a negative `ri` or `ci` omits that structure). Row 0 is scaled by 100 so that scaling balancing has work to do, and A has a skew part so that some eigenvalues are complex.
*
* @private
* @param {integer} N - order
* @param {integer} seed - seed
* @param {integer} ri - isolated row
* @param {integer} ci - isolated column
* @returns {Object} `{ A, B }`
*/
function permutablePair( N, seed, ri, ci ) {
	const rand = lcg( seed );
	const A = new Float64Array( N * N );
	const B = new Float64Array( N * N );
	let skew;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( i < j ) {
				skew = 0.8;
			} else if ( i > j ) {
				skew = -0.8;
			} else {
				skew = 0.0;
			}
			A[ i + ( j * N ) ] = ( rand() + skew ) * ( ( i === 0 ) ? 100.0 : 1.0 );
			B[ i + ( j * N ) ] = ( ( i === j ) ? 4.0 : 0.0 ) + rand();
		}
	}
	for ( j = 0; j < N; j++ ) {
		if ( ri >= 0 && j !== ri ) {
			A[ ri + ( j * N ) ] = 0.0;
			B[ ri + ( j * N ) ] = 0.0;
		}
		if ( ci >= 0 && j !== ci ) {
			A[ j + ( ci * N ) ] = 0.0;
			B[ j + ( ci * N ) ] = 0.0;
		}
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Returns the one-norm of a column-major N-by-N matrix.
*
* @private
* @param {integer} N - order
* @param {Float64Array} M - matrix
* @returns {number} norm
*/
function norm1( N, M ) {
	let best = 0.0;
	let s;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < N; i++ ) {
			s += Math.abs( M[ i + ( j * N ) ] );
		}
		best = Math.max( best, s );
	}
	return best;
}

/**
* Returns component `k` of eigenvector `j` as `[ re, im ]`; a complex-conjugate pair (`ALPHAI[j] > 0`) is stored as columns `j` (real part) and `j+1` (imaginary part).
*
* @private
* @param {Float64Array} V - eigenvectors (column-major)
* @param {integer} N - order
* @param {Float64Array} AI - imaginary parts of alpha
* @param {integer} j - eigenvector index
* @param {integer} k - component index
* @returns {Array} `[ re, im ]`
*/
function component( V, N, AI, j, k ) {
	if ( AI[ j ] > 0.0 ) {
		return [ V[ k + ( j * N ) ], V[ k + ( ( j + 1 ) * N ) ] ];
	}
	if ( AI[ j ] < 0.0 ) {
		return [ V[ k + ( ( j - 1 ) * N ) ], -V[ k + ( j * N ) ] ];
	}
	return [ V[ k + ( j * N ) ], 0.0 ];
}

/**
* Asserts the generalized eigen-residual of every right eigenvector (`beta*A*v - alpha*B*v = 0`) or left eigenvector (`u^H*(beta*A - alpha*B) = 0`, i.e. `(beta*A^T - conj(alpha)*B^T)*u = 0`), relative to the norms.
*
* @private
* @param {integer} N - order
* @param {Float64Array} A - original A (column-major)
* @param {Float64Array} B - original B (column-major)
* @param {Float64Array} AR - real parts of alpha
* @param {Float64Array} AI - imaginary parts of alpha
* @param {Float64Array} BE - beta
* @param {Float64Array} V - eigenvectors (column-major)
* @param {boolean} left - whether `V` holds left eigenvectors
* @param {string} msg - message
*/
function assertResiduals( N, A, B, AR, AI, BE, V, left, msg ) {
	const anrm = norm1( N, A );
	const bnrm = norm1( N, B );
	let vnrm;
	let res;
	let ar;
	let ai;
	let br;
	let rr;
	let ri;
	let cr;
	let ci;
	let a;
	let b;
	let v;
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		ar = AR[ j ];
		ai = ( left ) ? -AI[ j ] : AI[ j ];
		br = BE[ j ];
		vnrm = 0.0;
		res = 0.0;
		for ( i = 0; i < N; i++ ) {
			rr = 0.0;
			ri = 0.0;
			for ( k = 0; k < N; k++ ) {
				a = ( left ) ? A[ k + ( i * N ) ] : A[ i + ( k * N ) ];
				b = ( left ) ? B[ k + ( i * N ) ] : B[ i + ( k * N ) ];
				v = component( V, N, AI, j, k );
				cr = ( br * a ) - ( ar * b );
				ci = -ai * b;
				rr += ( cr * v[ 0 ] ) - ( ci * v[ 1 ] );
				ri += ( cr * v[ 1 ] ) + ( ci * v[ 0 ] );
			}
			res = Math.max( res, Math.hypot( rr, ri ) );
			v = component( V, N, AI, j, i );
			vnrm = Math.max( vnrm, Math.hypot( v[ 0 ], v[ 1 ] ) );
		}
		assert.ok( vnrm > 0.0, msg + ': eigenvector ' + j + ' is zero' );
		assert.ok( res <= 1e-12 * N * vnrm * ( ( Math.abs( br ) * anrm ) + ( Math.hypot( ar, ai ) * bnrm ) ), msg + ': residual of eigenvector ' + j + ' is ' + res );
	}
}

/**
* Returns the eigenvalues `alpha/beta` as `[ re, im ]` pairs sorted by real then imaginary part.
*
* @private
* @param {integer} N - order
* @param {Float64Array} AR - real parts of alpha
* @param {Float64Array} AI - imaginary parts of alpha
* @param {Float64Array} BE - beta
* @returns {Array} sorted eigenvalues
*/
function sortedEigenvalues( N, AR, AI, BE ) {
	const out = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		out.push( [ AR[ i ] / BE[ i ], AI[ i ] / BE[ i ] ] );
	}
	out.sort( function cmp( x, y ) {
		if ( Math.abs( x[ 0 ] - y[ 0 ] ) > 1e-8 * ( 1.0 + Math.abs( x[ 0 ] ) ) ) {
			return x[ 0 ] - y[ 0 ];
		}
		return x[ 1 ] - y[ 1 ];
	});
	return out;
}

/**
* Asserts two sorted eigenvalue lists agree to a relative tolerance.
*
* @private
* @param {Array} actual - actual
* @param {Array} expected - expected
* @param {string} msg - message
*/
function assertEigenvaluesClose( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.hypot( actual[ i ][ 0 ] - expected[ i ][ 0 ], actual[ i ][ 1 ] - expected[ i ][ 1 ] ) <= 1e-10 * ( 1.0 + Math.hypot( expected[ i ][ 0 ], expected[ i ][ 1 ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Runs dggev on copies of (A, B) and returns the outputs.
*
* @private
* @param {string} jobv - `'compute-vectors'` or `'no-vectors'` (both sides)
* @param {integer} N - order
* @param {Float64Array} A - A (column-major)
* @param {Float64Array} B - B (column-major)
* @returns {Object} outputs
*/
function runPair( jobv, N, A, B ) {
	const out = {
		'AR': new Float64Array( N ),
		'AI': new Float64Array( N ),
		'BE': new Float64Array( N ),
		'VL': new Float64Array( N * N ),
		'VR': new Float64Array( N * N )
	};
	out.info = dggev( jobv, jobv, N, new Float64Array( A ), 1, N, 0, new Float64Array( B ), 1, N, 0, out.AR, 1, 0, out.AI, 1, 0, out.BE, 1, 0, out.VL, 1, N, 0, out.VR, 1, N, 0, new Float64Array( 8 * N ), 1, 0 );
	return out;
}

test( 'dggev (strided): a pair that balancing permutes (an isolated interior row and column) gives left and right eigenvectors satisfying the eigen-residual', function t() {
	const cases = [ [ 5, 7, 1, 3 ], [ 6, 11, 2, 1 ], [ 4, 3, 1, -1 ], [ 4, 5, -1, 2 ] ];
	let out;
	let p;
	let c;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		c = cases[ i ];
		p = permutablePair( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
		out = runPair( 'compute-vectors', c[ 0 ], p.A, p.B );
		assert.equal( out.info, 0, 'info' );
		assertResiduals( c[ 0 ], p.A, p.B, out.AR, out.AI, out.BE, out.VR, false, 'case ' + i + ' VR' );
		assertResiduals( c[ 0 ], p.A, p.B, out.AR, out.AI, out.BE, out.VL, true, 'case ' + i + ' VL' );
	}
});

test( 'dggev (strided): without vectors, a general pair (with and without permutable structure) gives the eigenvalues of the run with vectors', function t() {
	const cases = [ [ 4, 13, -1, -1 ], [ 5, 17, -1, -1 ], [ 5, 7, 1, 3 ], [ 6, 11, 2, 1 ] ];
	let ref;
	let out;
	let p;
	let c;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		c = cases[ i ];
		p = permutablePair( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
		ref = runPair( 'compute-vectors', c[ 0 ], p.A, p.B );
		assertResiduals( c[ 0 ], p.A, p.B, ref.AR, ref.AI, ref.BE, ref.VR, false, 'case ' + i + ' VR' );
		out = runPair( 'no-vectors', c[ 0 ], p.A, p.B );
		assert.equal( out.info, 0, 'info' );
		assertEigenvaluesClose( sortedEigenvalues( c[ 0 ], out.AR, out.AI, out.BE ), sortedEigenvalues( c[ 0 ], ref.AR, ref.AI, ref.BE ), 'case ' + i );
	}
});
