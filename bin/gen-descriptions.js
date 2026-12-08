/**
 * Compute clean, appropriately-short, Unicode-formatted module descriptions
 * from data/routines.json (the source of truth), and emit them to
 * data/descriptions.generated.json keyed by routine name (lowercase).
 *
 * Background: the per-module README taglines, docs/repl.txt, and some
 * package.json "description" fields were truncated mid-sentence (the README
 * generator read only the first physical JSDoc line, and a codemod turned
 * clause-continuing commas into sentence-ending periods). The full text is
 * intact in routines.json. This regenerates a correct short description:
 * the first sentence, minus the trailing dimensional qualifier
 * ("..., where A is an N-by-N matrix"), with Fortran math turned into
 * Unicode (A**T -> Aᵀ, alpha*A*x -> α·A·x, etc.).
 *
 * A few routines have garbled source briefs (flattened ASCII-art tables) or
 * only a terse placeholder; those are supplied by OVERRIDES below.
 *
 * Usage:
 *   node bin/gen-descriptions.js            # write data/descriptions.generated.json
 *   node bin/gen-descriptions.js --print R  # print the description for routine R
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';

const ROOT = resolve( import.meta.dirname, '..' );

// Hand-written descriptions for routines whose routines.json brief is
// garbled (flattened matrix layouts) or an unusable terse placeholder.
const OVERRIDES = {
	dormbr: 'Multiplies a general matrix by the orthogonal matrix Q or P from a bidiagonal reduction',
	zunmbr: 'Multiplies a general matrix by the unitary matrix Q or P from a bidiagonal reduction',
	dggsvp3: 'Computes orthogonal matrices U, V, and Q that reduce a matrix pair to triangular form for the generalized SVD',
	dggsvp: 'Computes orthogonal matrices U, V, and Q that reduce a matrix pair to triangular form for the generalized SVD',
	zlansf: 'Returns the one-norm, Frobenius norm, infinity-norm, or largest absolute value of a complex Hermitian matrix in RFP format',
	dlauu2: 'Computes the product U·Uᵀ or Lᵀ·L, where U and L are upper or lower triangular matrices',
	dlauum: 'Computes the product U·Uᵀ or Lᵀ·L, where U and L are upper or lower triangular matrices',
	zlauu2: 'Computes the product U·Uᴴ or Lᴴ·L, where U and L are upper or lower triangular matrices',
	zlauum: 'Computes the product U·Uᴴ or Lᴴ·L, where U and L are upper or lower triangular matrices',

	// QR/LQ factorizations whose upstream brief flattens a matrix-block layout.
	dgeqrf: 'Computes a QR factorization of a real M-by-N matrix (A = Q·R)',
	zgeqrf: 'Computes a QR factorization of a complex M-by-N matrix (A = Q·R)',
	dgelqf: 'Computes an LQ factorization of a real M-by-N matrix (A = L·Q)',
	zgelqf: 'Computes an LQ factorization of a complex M-by-N matrix (A = L·Q)',

	// Apply-Q routines whose brief flattens a SIDE/TRANS case table.
	dormqr: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from a QR factorization',
	zunmqr: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a QR factorization',
	dormlq: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from an LQ factorization',
	zunmlq: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from an LQ factorization',
	dormql: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from a QL factorization',
	zunmql: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a QL factorization',
	dormrq: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from an RQ factorization',
	zunmrq: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from an RQ factorization',
	dormtr: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from a symmetric tridiagonal reduction',
	zunmtr: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a Hermitian tridiagonal reduction',
	dormhr: 'Multiplies a general real matrix by the orthogonal matrix Q (or its transpose) from a Hessenberg reduction',
	zunmhr: 'Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a Hessenberg reduction',

	// Briefs cut at a product written `H(k) . . . H(1)` (ticket 0159).
	dopgtr: 'Generates the real orthogonal matrix Q determined by DSPTRD when reducing a symmetric matrix in packed storage to tridiagonal form',
	zupgtr: 'Generates the complex unitary matrix Q determined by ZHPTRD when reducing a Hermitian matrix in packed storage to tridiagonal form',
	dorgtr: 'Generates the real orthogonal matrix Q determined by DSYTRD when reducing a symmetric matrix to tridiagonal form',
	zungtr: 'Generates the complex unitary matrix Q determined by ZHETRD when reducing a Hermitian matrix to tridiagonal form',
	dorghr: 'Generates the real orthogonal matrix Q determined by DGEHRD when reducing a general matrix to Hessenberg form',
	zunghr: 'Generates the complex unitary matrix Q determined by ZGEHRD when reducing a general matrix to Hessenberg form',
	dorgql: 'Generates an M-by-N real matrix Q with orthonormal columns, the last N columns of a product of K elementary reflectors as returned by DGEQLF',
	zungql: 'Generates an M-by-N complex matrix Q with orthonormal columns, the last N columns of a product of K elementary reflectors as returned by ZGEQLF',
	dorgqr: 'Generates an M-by-N real matrix Q with orthonormal columns, the first N columns of a product of K elementary reflectors as returned by DGEQRF',
	zungqr: 'Generates an M-by-N complex matrix Q with orthonormal columns, the first N columns of a product of K elementary reflectors as returned by ZGEQRF',
	dorglq: 'Generates an M-by-N real matrix Q with orthonormal rows, the first M rows of a product of K elementary reflectors as returned by DGELQF',
	zunglq: 'Generates an M-by-N complex matrix Q with orthonormal rows, the first M rows of a product of K elementary reflectors as returned by ZGELQF',
	dorgrq: 'Generates an M-by-N real matrix Q with orthonormal rows, the last M rows of a product of K elementary reflectors as returned by DGERQF',
	zungrq: 'Generates an M-by-N complex matrix Q with orthonormal rows, the last M rows of a product of K elementary reflectors as returned by ZGERQF',
	dorgl2: 'Generates an M-by-N real matrix Q with orthonormal rows, the first M rows of a product of K elementary reflectors as returned by DGELQF (unblocked algorithm)',
	zung2r: 'Generates an M-by-N complex matrix Q with orthonormal columns, the first N columns of a product of K elementary reflectors as returned by ZGEQRF (unblocked algorithm)',

	// Briefs that lost their formula or name.
	dlapy2: 'Returns sqrt(x² + y²), taking care not to cause unnecessary overflow and unnecessary underflow',
	dlapy3: 'Returns sqrt(x² + y² + z²), taking care not to cause unnecessary overflow and unnecessary underflow',
	dlagtm: 'Performs a matrix-matrix product of the form B := α·A·X + β·B, where A is a tridiagonal matrix',
	zlagtm: 'Performs a matrix-matrix product of the form B := α·A·X + β·B, where A is a complex tridiagonal matrix',
	zlaqps: 'Computes a step of QR factorization with column pivoting of a complex M-by-N matrix A by using Level 3 BLAS',
	dlaqz1: 'Sets v to a scalar multiple of the first column of the QZ double-shift product for a 3-by-3 matrix pencil (A,B)'
};

const SUP = { T: 'ᵀ', H: 'ᴴ' };

// Turn Fortran math notation into Unicode.
function toUnicode( s ) {
	// Transpose/conjugate-transpose: A**T, A^T, A**H, A^H -> Aᵀ / Aᴴ
	s = s.replace( /\*\*\s*([TH])\b/g, ( _m, c ) => SUP[ c ] );
	s = s.replace( /\^\s*([TH])\b/g, ( _m, c ) => SUP[ c ] );
	// Greek scalars / eigenvalue
	s = s.replace( /\bconjg\(\s*alpha\s*\)/g, 'conj(α)' );
	s = s.replace( /\balpha\b/g, 'α' ).replace( /\bbeta\b/g, 'β' );
	s = s.replace( /\(\s*lambda\s*\)|\blambda\b/g, 'λ' );
	// Capitalize matrix-property adjectives that LAPACK briefs lowercase.
	s = s.replace( /\bhermitian\b/g, 'Hermitian' );
	// Remaining multiplication '*' between operands -> middle dot
	s = s.replace( /\s*\*\s*/g, '·' );
	// Comparisons
	s = s.replace( /<=/g, '≤' ).replace( />=/g, '≥' ).replace( /!=/g, '≠' );
	// Tighten "op( A )" -> "op(A)".
	s = s.replace( /\bop\(\s*([A-Z])\s*\)/g, 'op($1)' );
	return s;
}

// Expand LAPACK's terse matrix-type codes used in driver briefs.
const MATRIX_CODES = [
	[ /\bfor GB matrices\b/g, 'for general band matrices' ],
	[ /\bfor GE matrices\b/g, 'for general matrices' ],
	[ /\bfor GT matrices\b/g, 'for general tridiagonal matrices' ],
	[ /\bfor HE matrices\b/g, 'for Hermitian matrices' ],
	[ /\bfor PB matrices\b/g, 'for positive definite band matrices' ],
	[ /\bfor PO matrices\b/g, 'for positive definite matrices' ],
	[ /\bfor PT matrices\b/g, 'for positive definite tridiagonal matrices' ],
	[ /\bfor SY matrices\b/g, 'for symmetric matrices' ],
	// "OTHER" is a non-informative catch-all — drop the trailing clause.
	[ /\s+for OTHER matrices\b/g, '' ]
];
function expandCodes( s ) {
	for ( const [ re, rep ] of MATRIX_CODES ) s = s.replace( re, rep );
	return s;
}

// First sentence, dimensional-qualifier trimmed. Depth-aware so we do not
// split on a period inside parentheses (e.g. `|Re(.)|`).
function shorten( raw ) {
	let s = raw.trim();
	// Rejoin words split by a line-break hyphen (e.g. "trans- formation").
	s = s.replace( /([a-z])-\s+([a-z])/g, '$1$2' );
	// Drop a trailing ", where ..." (or " where ...") qualifier.
	s = s.split( /,?\s+where\s+/i )[ 0 ];
	// Stop at the first real sentence boundary: ". " followed by a capital,
	// but not inside parens and not a decimal.
	let depth = 0;
	for ( let i = 0; i < s.length; i++ ) {
		const ch = s[ i ];
		if ( ch === '(' ) depth++;
		else if ( ch === ')' ) depth = Math.max( 0, depth - 1 );
		else if ( ch === '.' && depth === 0 ) {
			const next = s.slice( i + 1 );
			if ( /^\s+[A-Z]/.test( next ) ) { s = s.slice( 0, i ); break; }
		}
	}
	s = s.replace( /\s+/g, ' ' ).replace( /[\s,;:.]+$/, '' ).trim();
	// A dropped article in the LAPACK driver briefs.
	s = s.replace( /\bsolution to system of\b/, 'solution to a system of' );
	return s;
}

function buildDescription( name, raw ) {
	const key = name.toLowerCase();
	if ( OVERRIDES[ key ] ) return OVERRIDES[ key ];
	if ( !raw ) return null;
	return toUnicode( expandCodes( shorten( raw ) ) );
}

// --- load routines.json -----------------------------------------------------

const data = JSON.parse( readFileSync( join( ROOT, 'data', 'routines.json' ), 'utf8' ) );
const out = {};
for ( const alg of data.routines ) {
	for ( const v of ( alg.variants || [] ) ) {
		const desc = buildDescription( v.name, v.description );
		if ( desc ) out[ v.name.toLowerCase() ] = desc;
	}
}
// Overrides that may not correspond to a routines.json variant.
for ( const k of Object.keys( OVERRIDES ) ) {
	if ( !out[ k ] ) out[ k ] = OVERRIDES[ k ];
}

// A LAPACK brief names a single-precision sibling (`sgeqlf`, `cgerqf`, and in
// complex briefs sometimes `sgetc2`) in a double-precision routine's text:
// name the routine of the same precision and type.
for ( const k of Object.keys( out ) ) {
	const from = { d: 's', z: 'cs' }[ k[ 0 ] ];
	if ( from ) {
		out[ k ] = out[ k ].replace( /\b([a-z][a-z0-9_]{3,8})\b/g, ( w ) => ( from.includes( w[ 0 ] ) && out[ w ] && out[ k[ 0 ] + w.slice( 1 ) ] ) ? k[ 0 ] + w.slice( 1 ) : w );
	}
}

const printArg = process.argv.indexOf( '--print' );
if ( printArg !== -1 ) {
	const r = ( process.argv[ printArg + 1 ] || '' ).toLowerCase();
	console.log( out[ r ] || '(no description for ' + r + ')' );
} else {
	const path = join( ROOT, 'data', 'descriptions.generated.json' );
	writeFileSync( path, JSON.stringify( out, null, 2 ) + '\n' );
	console.log( 'Wrote ' + Object.keys( out ).length + ' descriptions to data/descriptions.generated.json' );
}
