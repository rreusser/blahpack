

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgebak from './../lib/strided.js';

// FIXTURES //

import job_b_side_r from './fixtures/job_b_side_r.json' with { type: 'json' };
import job_b_side_l from './fixtures/job_b_side_l.json' with { type: 'json' };
import job_s_side_r from './fixtures/job_s_side_r.json' with { type: 'json' };
import job_p_side_r from './fixtures/job_p_side_r.json' with { type: 'json' };
import ilo_eq_ihi from './fixtures/ilo_eq_ihi.json' with { type: 'json' };
import job_s_side_l from './fixtures/job_s_side_l.json' with { type: 'json' };
import job_p_side_l from './fixtures/job_p_side_l.json' with { type: 'json' };
import nonidentity_v from './fixtures/nonidentity_v.json' with { type: 'json' };

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		const relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Extracts the NxM submatrix from a column-major flat array with leading dimension LDV.
* Fixture matrices are stored as column-major NxM blocks (the print_matrix subroutine
* outputs columns of length N, M columns).
*/
function extractColMajor( flat, N, M ) {
	const out = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out.push( flat[ j * N + i ] );
		}
	}
	return out;
}

/**
* Creates a Float64Array of size LDV*M in column-major layout from an NxM column-major flat array.
* LDV >= N. Extra rows (LDV - N) are zero-padded.
*/
function makeV( flat, N, M, LDV ) {
	const arr = new Float64Array( LDV * M );
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			arr[ j * LDV + i ] = flat[ j * N + i ];
		}
	}
	return arr;
}

/**
* Extracts an NxM submatrix from a column-major Float64Array with leading dimension LDV.
*/
function extractV( arr, N, M, LDV ) {
	const out = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			out.push( arr[ j * LDV + i ] );
		}
	}
	return out;
}

// TESTS //

test( 'dgebak: JOB=B, SIDE=R — right eigenvectors with full back-transform', function t() {
	const tc = job_b_side_r;
	const N = 4;
	const M = 4;
	const LDV = 5;

	// SCALE from dgebal('both', ...) on the test matrix:
	const scale = new Float64Array( tc.scale );

	// V = identity (eigenvectors of balanced matrix):
	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );

	// ilo = 0, ihi = 3 (0-based; the fixture holds Fortran ILO = 1, IHI = 4)
	const info = dgebak( 'both', 'right', N, tc.ilo - 1, tc.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=B, SIDE=L — left eigenvectors with full back-transform', function t() {
	const tcR = job_b_side_r; // for scale/ilo/ihi
	const tc = job_b_side_l;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tcR.scale );

	// V = identity:
	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );

	const info = dgebak( 'both', 'left', N, tcR.ilo - 1, tcR.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=S, SIDE=R — scaling only', function t() {
	const tcR = job_b_side_r;
	const tc = job_s_side_r;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tcR.scale );

	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );

	const info = dgebak( 'scale', 'right', N, tcR.ilo - 1, tcR.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=P, SIDE=R — permutation only', function t() {
	const tcR = job_b_side_r;
	const tc = job_p_side_r;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tcR.scale );

	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );

	const info = dgebak( 'permute', 'right', N, tcR.ilo - 1, tcR.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=N — no-op, returns immediately', function t() {
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );
	const Vcopy = new Float64Array( V );

	const info = dgebak( 'none', 'right', N, 0, 3, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	// V should be unchanged:
	for ( i = 0; i < V.length; i++ ) {
		assert.equal( V[ i ], Vcopy[ i ] );
	}
});

test( 'dgebak: N=0 — quick return', function t() {
	const scale = new Float64Array( 0 );
	const V = new Float64Array( 0 );

	const info = dgebak( 'both', 'right', 0, 0, -1, scale, 1, 0, 0, V, 1, 1, 0 );

	assert.equal( info, 0 );
});

test( 'dgebak: M=0 — quick return', function t() {
	const scale = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const V = new Float64Array( 0 );

	const info = dgebak( 'both', 'right', 4, 0, 3, scale, 1, 0, 0, V, 1, 4, 0 );

	assert.equal( info, 0 );
});

test( 'dgebak: ILO=IHI — skips scaling, does permutation only', function t() {
	const tc = ilo_eq_ihi;
	const N = 3;
	const M = 2;
	const LDV = 5;

	// SCALE encodes 0-based permutations: row 0 swaps with row 2 (Fortran SCALE(1)=3), row 2 with row 0
	const scale = new Float64Array( [ 2.0, 1.0, 0.0 ] );

	// V input:
	// col-major: V(1,1)=1, V(2,1)=3, V(3,1)=5, V(1,2)=2, V(2,2)=4, V(3,2)=6
	const Vdata = [ 1.0, 3.0, 5.0, 2.0, 4.0, 6.0 ];
	const V = makeV( Vdata, N, M, LDV );

	// ilo = ihi = 1 (0-based; Fortran ILO = IHI = 2)
	const info = dgebak( 'both', 'right', N, 1, 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=S, SIDE=L — left eigenvectors, scaling only', function t() {
	const tc = job_s_side_l;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tc.scale );

	// V input (non-identity):
	const Vdata = [
		2.0, 0.0, 1.0, 0.5,   // col 1
		0.5, 3.0, 0.0, 1.0,   // col 2
		1.0, 0.0, 2.0, 0.5,   // col 3
		0.0, 1.0, 0.5, 2.0    // col 4
	];
	const V = makeV( Vdata, N, M, LDV );

	const info = dgebak( 'scale', 'left', N, 0, 3, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: JOB=P, SIDE=L — left eigenvectors, permutation only', function t() {
	const tcR = job_b_side_r;
	const tc = job_p_side_l;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tcR.scale );

	const Vdata = [];
	let i, j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			Vdata.push( i === j ? 1.0 : 0.0 );
		}
	}
	const V = makeV( Vdata, N, M, LDV );

	const info = dgebak( 'permute', 'left', N, tcR.ilo - 1, tcR.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});

test( 'dgebak: non-identity V with JOB=B, SIDE=R', function t() {
	const tc = nonidentity_v;
	const N = 4;
	const M = 4;
	const LDV = 5;

	const scale = new Float64Array( tc.scale );

	// V input (non-identity):
	const Vdata = [
		2.0, 0.0, 1.0, 0.5,   // col 1
		0.5, 3.0, 0.0, 1.0,   // col 2
		1.0, 0.0, 2.0, 0.5,   // col 3
		0.0, 1.0, 0.5, 2.0    // col 4
	];
	const V = makeV( Vdata, N, M, LDV );

	// Use same ILO/IHI from the first test (dgebal output on the same matrix)
	const tcFirst = job_b_side_r;
	const info = dgebak( 'both', 'right', N, tcFirst.ilo - 1, tcFirst.ihi - 1, scale, 1, 0, M, V, 1, LDV, 0 );

	assert.equal( info, 0 );
	const expected = extractColMajor( tc.V, N, M );
	const actual = extractV( V, N, M, LDV );
	assertArrayClose( actual, expected, 1e-14, 'V' );
});
