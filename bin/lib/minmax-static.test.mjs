/**
* Tests of the floating-point MAX/MIN classifier (ticket 0167, bin/minmax-static.mjs).
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import { statements, declaredTypes } from './fortran-order.mjs';
import { sites } from '../minmax-static.mjs';

const DECLS = '      INTEGER            I, J, N, LDA\n      DOUBLE PRECISION   AMAX, SMIN, SMLNUM, S( * ), A( LDA, * )\n      COMPLEX*16         Z\n      DOUBLE PRECISION   DLAMCH, CABS1\n';

function found( body ) {
	const st = statements( DECLS + body, false );
	return sites( st, declaredTypes( st ) ).map( ( s ) => s.kind + ':' + s.ops );
}

test( 'integer MAX/MIN (dimensions, indices) are not floating point', () => {
	assert.deepEqual( found( '      IF( LDA.LT.MAX( 1, N ) ) INFO = -3\n      J = MIN( N, I+1 )\n' ), [] );
});

test( 'a real name, array element, literal, intrinsic or typed function makes a site floating point', () => {
	assert.deepEqual( found( '      SMIN = MIN( SMIN, S( I ) )\n      AMAX = MAX( AMAX, S( I ) )\n' ), [ 'min:1', 'max:1' ] );
	assert.deepEqual( found( '      X = MAX( 1, N )*0.5D0 + MAX( DBLE( N ), 1 )\n' ), [ 'max:1' ] );
	assert.deepEqual( found( '      X = MAX( DLAMCH( \'S\' ), CABS1( Z ) )\n' ), [ 'max:1' ] );
	assert.deepEqual( found( '      X = MAX( ABS( A( I, J ) ), SMLNUM )\n      K = MAX( ABS( I ), J )\n' ), [ 'max:1' ] );
});

test( 'a MAX nested directly in a MIN is counted, and k arguments are k-1 operations', () => {
	assert.deepEqual( found( '      S( I ) = 1 / MIN( MAX( S( I ), SMLNUM ), AMAX )\n' ), [ 'min:1', 'max:1' ] );
	assert.deepEqual( found( '      AMAX = MAX( AMAX, S( I ), S( J ) )\n' ), [ 'max:2' ] );
});

test( 'a continued statement is one statement; DMAX1 is always floating point', () => {
	assert.deepEqual( found( '      AMAX = MAX( AMAX,\n     $       S( I ) )\n      I = DMAX1( J, N )\n' ), [ 'max:1', 'max:1' ] );
});
