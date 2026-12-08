/**
* Tests of the Fortran evaluation-order candidates (ticket 0161, bin/lib/fortran-order.mjs).
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import { statements, splitTop, declaredTypes, shapesOf, candidates } from './fortran-order.mjs';

function shapes( decls, stmt ) {
	return shapesOf( stmt, declaredTypes( statements( decls, false ) ) );
}

const REAL = '      DOUBLE PRECISION   A, B, C, D, X, Y, AKK, BKK, GAM, TA, TB\n      INTEGER            I, J, K, N, IR\n';
const CPLX = '      COMPLEX*16         ALPHA, BETA, TEMP, TEMP1, TEMP2, Y( * ), A( LDA, * ), C( LDC, * ), X( * )\n      DOUBLE PRECISION   S, R\n      INTEGER            I, J, K\n';

test( 'statements: joins fixed-form continuations and drops comments and labels', () => {
	const src = '*     comment\n      Y( J ) = Y( J ) + TEMP1*A( J, J ) +\n     $         ALPHA*TEMP2\n   10 CONTINUE\n';
	assert.deepEqual( statements( src, false ), [
		{ 'line': 2, 'text': 'Y(J)=Y(J)+TEMP1*A(J,J)+ALPHA*TEMP2' },
		{ 'line': 4, 'text': 'CONTINUE' }
	] );
});

test( 'statements: free form joins & continuations, and a leading c is code', () => {
	const src = 'c = f2 * w**2 + & ! comment\n    & g2\n';
	assert.deepEqual( statements( src, true ), [ { 'line': 1, 'text': 'C=F2*W**2+G2' } ] );
});

test( 'splitTop: ignores unary and exponent signs and nested operators', () => {
	assert.deepEqual( splitTop( 'X-1.0D-3*(A+B)+-C', '+-' ), [ [ '', 'X' ], [ '-', '1.0D-3*(A+B)' ], [ '+', '-C' ] ] );
});

test( 'accumulate: X = X ± A ± B, floating point only', () => {
	assert.deepEqual( shapes( REAL, 'WORK(I+4*N)=WORK(I+4*N)-TA-TB' ), [ 'accumulate' ] );
	assert.deepEqual( shapes( REAL, 'A=A+B*C+D*X' ), [ 'accumulate' ] );
	assert.deepEqual( shapes( REAL, 'A=A+B' ), [], 'two terms: nothing to regroup' );
	assert.deepEqual( shapes( REAL, 'A=B+A+C' ), [], 'the left-hand side is not the first term' );
	assert.deepEqual( shapes( REAL, 'K=K+N-J+1' ), [], 'integer index arithmetic is exact' );
	assert.deepEqual( shapes( REAL, 'IF(J.GT.1)A=A-B-C' ), [ 'accumulate' ], 'a logical IF guards the statement' );
});

test( 'complex-term: a complex product after the first term of a sum', () => {
	assert.deepEqual( shapes( CPLX, 'C(I,J)=BETA*C(I,J)+TEMP1*A(I,I)+ALPHA*TEMP2' ), [ 'complex-term' ] );
	assert.deepEqual( shapes( CPLX, 'Y(J)=Y(J)+ALPHA*TEMP' ), [ 'complex-term' ] );
	assert.deepEqual( shapes( CPLX, 'C(I,J)=C(I,J)-DCONJG(A(I,K))*TEMP' ), [ 'complex-term' ] );
	assert.deepEqual( shapes( CPLX, 'TEMP=ALPHA*X(J)' ), [], 'a product alone' );
	assert.deepEqual( shapes( CPLX, 'TEMP=ALPHA*X(J)+Y(J)' ), [], 'the product is the first term' );
	assert.deepEqual( shapes( CPLX, 'Y(J)=Y(J)+S*X(J)' ), [], 'real times complex is componentwise' );
	assert.deepEqual( shapes( CPLX, 'Y(J)=Y(J)+DBLE(A(J,J))*X(J)' ), [], 'DBLE(...) is real' );
	assert.deepEqual( shapes( CPLX, 'R=R+S*S' ), [], 'a real statement' );
	assert.deepEqual( shapes( CPLX, 'TEMP=DCONJG(Y(J)+ALPHA*X(J))' ), [ 'complex-term' ], 'inside a function argument' );
});

test( 'power: A*X**k, A/X**k and variable exponents', () => {
	assert.deepEqual( shapes( REAL, 'AKK=AKK*BKK**2' ), [ 'power' ] );
	assert.deepEqual( shapes( REAL, 'AKK=AKK/BKK**2' ), [ 'power' ] );
	assert.deepEqual( shapes( REAL, 'A=B*(C-D)**2' ), [ 'power' ] );
	assert.deepEqual( shapes( REAL, 'A=ONE+A*(B/C)**2' ), [ 'power' ] );
	assert.deepEqual( shapes( REAL, 'A=B**IR' ), [ 'power' ], 'an integer variable exponent' );
	assert.deepEqual( shapes( REAL, 'A=B**2*C' ), [], 'the power comes first: (B*B)*C either way' );
	assert.deepEqual( shapes( REAL, 'A=B**2+C**2' ), [] );
	assert.deepEqual( shapes( REAL, 'A=X*SQRT(ONE+(Y/X)**2)' ), [], 'the power is inside an argument, alone in its term' );
});

test( 'candidates: lines and shapes of a whole routine', () => {
	const src = '      SUBROUTINE T( N, A, B )\n' + REAL + '      A = A + B*C + D*X\n      I = I + J - 1\n      A = B*C\n      END\n';
	assert.deepEqual( candidates( src, false ), [ { 'line': 4, 'stmt': 'A=A+B*C+D*X', 'shapes': [ 'accumulate' ] } ] );
});
