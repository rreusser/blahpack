/**
* Index-base probe (CONVENTIONS S12; tickets 0173, 0098, 0175): checks that what
* each routine does with its index arguments matches the base its spec
* declares (`index: true` scalars and `base: 0` arrays), which the wrapper
* validators, the generated docs and bin/twin-index-base.mjs all trust.
*
* 1.  Record: the module's own tests run with test/harness/replay-record.mjs
*     preloaded (as for bin/wrapper-replay.mjs), giving valid `strided.js`
*     calls.
* 2.  Relocate: each array argument of a call is copied into larger storage,
*     with poison before and after it (a workspace: before only, since a
*     routine may size its blocking from the workspace it gets) and, for a
*     matrix, `GAP` extra rows after each column (row-major: columns after
*     each row). Its offset and leading stride move with it, so the call
*     addresses the same elements.
* 3.  Probe inside the range: for each input scalar index (`intent` in or
*     inout), the call is made with that argument at each end of its declared
*     range (`RANGES`: 0 and N-1 for most; the two of a pair such as ILO..IHI
*     only widened), the other arguments as recorded. Each probe runs three
*     times, with the poison NaN, 0 and 0.375 (integers 0, 1, 2); the runs
*     must agree and leave the poison as it was. A probe that `strided.js`
*     rejects (a RangeError, or a negative INFO) is a finding too: its
*     validator disagrees with the declared range.
* 4.  Probe just outside: the value just past the end an index bounds (-1 for
*     ILO, N for IHI, both for a lone index such as J1), called through
*     base.js, must leave the storage (or be rejected) on at least one
*     recorded call. A routine that reads the index with another base stays
*     inside there, while a misread base at the other end shows in step 3.
*     `NOT_TIGHT` lists, with reasons, the ends where the reference itself
*     stays inside (a guarded or only-compared index).
* 5.  IL and IU select eigenvalues by count, not storage: `eigenOracle`;
*     DOL and DOU select eigenvectors by number: `vectorOracle`.
* 6.  Outputs: a scalar index the routine returns (a length-1 array) must lie
*     in its declared range, and so must each entry it writes to a `base: 0`
*     index array (`ARRAY_RANGES`), apart from the spec's `none` and `~p`
*     values: a routine that returns 1-based positions returns N for the last.
*     ARPACK's IPNTR has one range per entry (the fixed WORKL layout).
* 7.  Inputs: each entry a recorded call passes in a `base: 0` index array
*     must lie in its declared range (tests that pass the reference's 1-based
*     values pass N somewhere). Pivot arrays (IPIV, JPIV) are also probed as
*     in steps 3-4, every entry moved at once (a `~p` block entry stays one):
*     to each end of the range, and through base.js to one past the end.
* 8.  The recorded call itself, relocated, must stay inside its storage: one
*     that does not ignores an offset or a stride (dgerfs's WORK).
*
* A probe value need not make sense for the problem (ILO = 0 on a matrix
* balanced for ILO = 2); the routine only has to stay inside the storage,
* which it does for any value in the declared range.
*/

import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { record, layout, kindOf, decode, flat, isComplexArray, isArrayArg, retEqual, evalSpec, paramNames, bounded, CallTimeout } from './replay.js';

const require = createRequire( import.meta.url );
const specLib = require( '../../lint/lib/spec.cjs' );

// Recorded calls probed per module (spread over the recorded set).
const MAX_CALLS = Number( process.env.INDEX_PROBE_CALLS ) || 16;
// A recorded call whose two relocated runs take longer than this (ms) is not
// probed, and a module stops taking new calls after MODULE_MS.
const SLOW_MS = 400;
const MODULE_MS = 60000;
// Extra rows (columns, row-major) of poison after each matrix column (row).
const GAP = 2;
// Poison fills of the two runs.
// Each finite one hides some reads that NaN does not: 0 those only compared
// with zero (dtrexc tests T(IFST+1,IFST) != 0), 0.375 those only compared by
// size (NaN > t and 0 > t are both false).
const FILL = [ { 'float': NaN, 'int': 0 }, { 'float': 0.0, 'int': 1 }, { 'float': 0.375, 'int': 2 } ];

// --- declared ranges -------------------------------------------------------

// The valid range of each input index, as `[ lo, hi ]` JS expressions in the
// routine's `strided.js` argument names, evaluated with the recorded call's
// scalars. A routine's own entry replaces the default for that argument; an
// argument with no entry and no `N` argument must have one. `null` for an
// end means that end is not probed (with the reason in a comment).
const DEFAULT_RANGE = [ '0', 'N - 1' ];
const RANGES = {
	// A row index of A (N rows); `ilo`..`ihi` of the Hessenberg form.
	'dlaexc': { 'j1': [ '0', 'N - n1 - n2' ] },
	'dtgex2': { 'j1': [ '0', 'N - n1 - n2' ] },
	'ztgex2': { 'j1': [ '0', 'N - 2' ] },
	// I selects one of the two eigenvalues of a 2-by-2 problem.
	'dlaed5': { 'i': [ '0', '1' ] },
	'dlasd5': { 'i': [ '0', '1' ] },
	// V holds J + 1 columns (the reference's V(LDV,J)).
	'dgetv0': { 'J': [ '0', 'J' ] },
	// Q's first and last rows are 1..M by SIDE ('left': M).
	'dormhr': { 'ihi': [ 'ihi', "( side === 'left' ? M : N ) - 1" ] },
	'zunmhr': { 'ihi': [ 'ihi', "( side === 'left' ? M : N ) - 1" ] },
	// W(I - OFFSET) holds eigenvalue I: IFIRST >= OFFSET.
	'dlarrb': { 'ifirst': [ 'offset', 'ifirst' ], 'ilast': [ 'ilast', 'offset + N - 1' ] },
	'dlarrj': { 'ifirst': [ 'offset', 'ifirst' ], 'ilast': [ 'ilast', 'offset + N - 1' ] },
	// The qd array Z holds 4 entries per row (offset 0, stride 1 in the tests).
	// The dqds kernels: Z holds the qd array of rows I0..N0 and more (the
	// row count is not an argument), so N0 is not widened.
	'dlasq3': { 'n0': [ 'n0', 'n0' ] },
	'dlasq4': { 'n0': [ 'n0', 'n0' ], 'n0in': [ 'n0', 'n0in' ] },
	'dlasq5': { 'n0': [ 'n0', 'n0' ] },
	'dlasq6': { 'n0': [ 'n0', 'n0' ] },
	// J1 is the panel's first row in the submatrix: the reference passes 1 or 2.
	// J1 is where the panel starts in the submatrix (the reference passes 1
	// or 2); a later start must leave room for NB columns, so it is not widened.
	'dlasyf_aa': { 'j1': [ '0', 'j1' ] },
	'zlasyf_aa': { 'j1': [ '0', 'j1' ] },
	// The bulge-chasing kernels of dlaqz0/zlaqz0: the window ISTARTM..ISTOPM
	// (its upper end not widened: the column count of A is not an argument).
	'dlaqz2': { 'istopm': [ 'istopm', 'istopm' ], 'ihi': [ 'ihi', 'istopm' ] },
	'zlaqz1': { 'istopm': [ 'istopm', 'istopm' ], 'ihi': [ 'ihi', 'istopm' ] },
	// R lies in B1..BN.
	'dlar1v': { 'r': [ 'b1', 'bn' ] },
	'zlar1v': { 'r': [ 'b1', 'bn' ] },
	'dlarrv': { 'dol': [ '0', 'M - 1' ], 'dou': [ '0', 'M - 1' ] },
	'zlarrv': { 'dol': [ '0', 'M - 1' ], 'dou': [ '0', 'M - 1' ] },
	// K1..K2 index IPIV, whose recorded length is the call's own: N is the
	// column count of A, not a bound.
	'dlaswp': { 'k2': [ 'k1', 'k2' ] },
	'zlaswp': { 'k2': [ 'k1', 'k2' ] }
};
// Declared range of each output index (after the call), when it is not the
// default. The value may also be a sentinel listed in `none`.
const DEFAULT_OUT = [ '0', 'N - 1' ];
const OUT_RANGES = {};

// Which end of its range an index bounds the storage at. The lower index of
// a pair (ILO of ILO..IHI) is probed just below its range only: just above
// it, the pair is an empty range, which a routine may legitimately skip. The
// upper one (IHI) just above only. Any other index, both ends.
const LOWER = /^(ILO|ILOZ|KTOP|IL|I1|K1|B1|IFIRST|CLSTRT|DOL|I0|ISTARTM|QSTART|ZSTART)$/;
const UPPER = /^(IHI|IHIZ|KBOT|IU|I2|K2|BN|ILAST|CLEND|DOU|N0|ISTOPM)$/;

// The partner of each index of a pair, both ways.
const PAIRS = {};
[ [ 'ILO', 'IHI' ], [ 'ILOZ', 'IHIZ' ], [ 'KTOP', 'KBOT' ], [ 'IL', 'IU' ], [ 'I1', 'I2' ], [ 'K1', 'K2' ], [ 'B1', 'BN' ], [ 'IFIRST', 'ILAST' ], [ 'CLSTRT', 'CLEND' ], [ 'DOL', 'DOU' ], [ 'I0', 'N0' ], [ 'ISTARTM', 'ISTOPM' ] ].forEach( ( pr ) => {
	PAIRS[ pr[ 0 ] ] = pr[ 1 ];
	PAIRS[ pr[ 1 ] ] = pr[ 0 ];
});

// Ends past which the routine need not leave its storage, by routine and
// `argument:end`, with the reason.
const NOT_TIGHT = {
	'dlaed5': { 'i:below': 'any I other than the first selects the second eigenvalue', 'i:above': 'any I other than the first selects the second eigenvalue' },
	'dlasd5': { 'i:below': 'any I other than the first selects the second singular value', 'i:above': 'any I other than the first selects the second singular value' },
	'dlarrj': { 'ilast:above': 'W, WERR and WORK hold entries past ILAST - OFFSET (their lengths are not arguments)' },
	'dlaneg': { 'r:above': 'the forward sweep reads D(1:R-1), inside D for R = N + 1, and the backward sweep N-1..R is then empty' },
	'dlarrb': { 'ilast:above': 'W, WERR, WGAP and WORK hold entries past ILAST - OFFSET (their lengths are not arguments)', 'twist:below': 'an out-of-range TWIST is replaced by N, as in the reference', 'twist:above': 'an out-of-range TWIST is replaced by N, as in the reference' },
	'dlarrk': { 'iw:below': 'IW selects an eigenvalue by count (bisection), not storage', 'iw:above': 'IW selects an eigenvalue by count (bisection), not storage' },
	'dgetv0': { 'J:below': 'J only counts the earlier Arnoldi vectors to orthogonalize against (none for J <= 0)', 'J:above': 'V may hold more than J + 1 columns (its column count is not an argument)' },
	'dlaqz2': { 'ihi:above': 'IHI <= ISTOPM, and A may have more columns than ISTOPM + 1 (its column count is not an argument)' },
	'zlaqz1': { 'ihi:above': 'IHI <= ISTOPM, and A may have more columns than ISTOPM + 1 (its column count is not an argument)' },
	'dlasq3': { 'n0:above': 'Z may hold more rows than N0 + 1 (its row count is not an argument)' },
	'dlasq4': { 'n0:above': 'Z may hold more rows than N0 + 1 (its row count is not an argument)', 'n0in:below': 'N0IN is only compared with N0', 'n0in:above': 'N0IN is only compared with N0' },
	'dlasq5': { 'n0:above': 'Z may hold more rows than N0 + 1 (its row count is not an argument)' },
	'dlasq6': { 'n0:above': 'Z may hold more rows than N0 + 1 (its row count is not an argument)' },
	'dtgex2': { 'j1:above': 'the reference returns before touching storage when J1 + N1 + N2 > N' },
	'ztgex2': { 'j1:above': 'the reference returns before touching storage when J1 + 2 > N' },
	'dlasyf_aa': { 'j1:above': 'J1 is not widened, and a start one row later may still fit in A' },
	'zlasyf_aa': { 'j1:above': 'J1 is not widened, and a start one row later may still fit in A' },
	'dlar1v': { 'r:below': '-1 (the reference\'s R = 0) asks the routine to choose the twist index' },
	'zlar1v': { 'r:below': '-1 (the reference\'s R = 0) asks the routine to choose the twist index' },
	'dlarrv': { 'dol:below': 'DOL and DOU are compared with eigenvalue numbers; Z columns are named by them (J = DOL - 1, J = DOU) only for an eigenvalue numbered below DOL or above DOU, of which there is none at either end (the eigenvector oracle checks their base)', 'dou:above': 'DOL and DOU are compared with eigenvalue numbers; Z columns are named by them (J = DOL - 1, J = DOU) only for an eigenvalue numbered below DOL or above DOU, of which there is none at either end (the eigenvector oracle checks their base)' },
	'zlarrv': { 'dol:below': 'DOL and DOU are compared with eigenvalue numbers; Z columns are named by them (J = DOL - 1, J = DOU) only for an eigenvalue numbered below DOL or above DOU, of which there is none at either end (the eigenvector oracle checks their base)', 'dou:above': 'DOL and DOU are compared with eigenvalue numbers; Z columns are named by them (J = DOL - 1, J = DOU) only for an eigenvalue numbered below DOL or above DOU, of which there is none at either end (the eigenvector oracle checks their base)' }
};

// Declared value range of each position-holding integer array the spec marks
// `base: 0` (`INDEX_POSITIONS` in bin/spec-gen/build.cjs; ticket 0098), as
// `[ lo, hi ]` JS expressions in the routine's `strided.js` argument names.
// Every entry a routine writes must lie in it, be the spec's `none`, or (spec
// `blocks`) be `~p` with `p` in it: a routine that writes the reference's
// 1-based value writes N for the last position. By Fortran name: a range, a
// function of the argument names, or routine → range; `null` for an array
// whose values are not bounded by the call's scalars (reported unchecked).
// Default: 0..N-1.
const ARRAY_RANGES = {
	'IPIV': ( names, routine ) => ( ( /laswp$/.test( routine ) ) ? null : ( names.includes( 'M' ) ? [ '0', 'M - 1' ] : [ '0', 'N - 1' ] ) ),
	// dlaswp/zlaswp: IPIV names rows of A, whose row count is not an argument
	// (N counts columns); the solvers that call them are probed.
	// dlapmr/dlapmt restore K on exit: it is an input, which is not checked.
	'K': null,
	'INDEX': { 'dlamrg': [ '0', 'n1 + n2 - 1' ] },
	// dlasd2/dlasd7: N = NL + NR + 1 positions; GIVCOL may name row N + 1 when SQRE = 1.
	'IDX': [ '0', 'nl + nr' ],
	'IDXC': [ '0', 'nl + nr' ],
	'IDXP': [ '0', 'nl + nr' ],
	'IDXQ': [ '0', 'nl + nr' ],
	'PERM': { 'dlasd7': [ '0', 'nl + nr' ] },
	'GIVCOL': { 'dlasd7': [ '0', 'nl + nr + sqre' ] },
	// ARPACK: IPNTR(1:3) point to vectors of length N in WORKD; dsaupd and
	// dseupd point into WORKL by the fixed layout of dsaupd.f:582-595 and
	// dseupd.f:399-412 (LDH = NCV), so each of those entries has one value.
	'IPNTR': {
		'dgetv0': { 'entries': [ [ '0', 'N' ], [ '0', 'N' ] ] },
		'dsaitr': { 'entries': [ [ '0', '2 * N' ], [ '0', '2 * N' ], [ '0', '2 * N' ] ] },
		'dsaup2': { 'entries': [ [ '0', '2 * N' ], [ '0', '2 * N' ], [ '0', '2 * N' ] ] },
		'dsaupd': { 'entries': [ [ '0', '2 * N' ], [ '0', '2 * N' ], [ '0', '2 * N' ], [ '( ncv * ncv ) + ( 7 * ncv )', '( ncv * ncv ) + ( 7 * ncv )' ], [ '0', '0' ], [ '2 * ncv', '2 * ncv' ], [ '3 * ncv', '3 * ncv' ], null, null, null, [ '( ncv * ncv ) + ( 4 * ncv )', '( ncv * ncv ) + ( 4 * ncv )' ] ] },
		'dseupd': { 'entries': [ null, null, null, [ '( ncv * ncv ) + ( 8 * ncv )', '( ncv * ncv ) + ( 8 * ncv )' ], null, null, null, [ '4 * ncv', '4 * ncv' ], [ '5 * ncv', '5 * ncv' ], [ '6 * ncv', '6 * ncv' ] ] }
	},
	// dlaeda: pointers into Q, PERM and GIVCOL, where one past the last block
	// is valid and the length of the array pointed into (N lg N) is not an
	// argument, so no range tells a 0-based pointer from a 1-based one.
	'QPTR': null,
	'PRMPTR': null,
	'GIVPTR': null
};

// Arrays of which only the first `m` entries (the output count) are output;
// the rest is the reference's scratch (dlarrd compacts IBLOCK and INDEXW).
const COUNTED = /^(IBLOCK|INDEXW|IFAIL)$/;

/**
* Returns the declared value range of index array `p`, or null.
*
* @private
* @param {string} routine - routine name
* @param {Object} p - spec parameter
* @param {Array<string>} names - strided argument names
* @returns {(Array|null)} `[ lo, hi ]` expressions
*/
function arrayRangeOf( routine, p, names ) {
	let r = Object.prototype.hasOwnProperty.call( ARRAY_RANGES, p.fortran ) ? ARRAY_RANGES[ p.fortran ] : void 0;
	if ( typeof r === 'function' ) {
		r = r( names, routine );
	}
	if ( r && !Array.isArray( r ) ) {
		r = r[ routine ];
	}
	if ( r === void 0 ) {
		r = names.includes( 'N' ) ? DEFAULT_RANGE : null;
	}
	return r || null;
}

/**
* Checks the entries a call wrote to each index array; returns findings.
*
* @private
*/
function checkArrays( arrays, before, after, names, routine, pos, checked ) {
	const out = [];
	for ( const p of arrays ) {
		const r = arrayRangeOf( routine, p, names );
		const i = pos[ p.name ];
		const x = after[ i ];
		const x0 = before[ i ];
		if ( !r || !isIntArray( x ) ) {
			continue;
		}
		// The range of entry j: one for the array, or one per entry (IPNTR).
		const rangeAt = ( j ) => {
			let e = r;
			if ( !Array.isArray( r ) ) {
				const k = ( j - before[ i + 2 ] ) / before[ i + 1 ];
				e = ( Number.isInteger( k ) && k >= 0 ) ? r.entries[ k ] : null;
				if ( !e ) {
					return null;
				}
			}
			const a = evalRange( e[ 0 ], names, before );
			const b = evalRange( e[ 1 ], names, before );
			return ( a === null || b === null || b < a ) ? null : [ a, b ];
		};
		// The positions that hold output: the first `m` entries of a counted
		// array, else every entry the call changed.
		let at = null;
		const iM = names.findIndex( ( n ) => n === 'm' || n === 'M' );
		if ( COUNTED.test( p.fortran ) && iM >= 0 && isIntArray( after[ iM ] ) && after[ iM ].length === 1 ) {
			at = new Set();
			for ( let k = 0; k < after[ iM ][ 0 ]; k++ ) {
				at.add( after[ i + 2 ] + ( k * after[ i + 1 ] ) );
			}
		}
		for ( let j = 0; j < x.length; j++ ) {
			const v = x[ j ];
			if ( ( at && !at.has( j ) ) || v === x0[ j ] ) {
				continue;
			}
			const lh = rangeAt( j );
			if ( !lh ) {
				continue;
			}
			const lo = lh[ 0 ];
			const hi = lh[ 1 ];
			checked.add( p.name );
			if ( v === p.none || ( v >= lo && v <= hi ) || ( p.blocks && v < 0 && ~v >= lo && ~v <= hi ) ) {
				continue;
			}
			out.push( p.name + '[' + j + '] = ' + v + ', outside its declared range [' + lo + ', ' + hi + ']' + ( ( p.none === void 0 ) ? '' : ' (or ' + p.none + ')' ) );
			break;
		}
	}
	return out;
}

// Pivot arrays: each entry names a row or column on its own, so every entry
// can be moved to either end of the range (a block entry `~p` stays a block
// entry). Other input index arrays (ISPLIT, IBLOCK, dlaeda's pointers) are
// structured: only their recorded values are checked.
const PIVOTS = /^(IPIV|JPIV)$/;

// Routines that apply IPIV only to a vector in WORK (2N or 3N long) or pass
// it to a solver with WORK as the right-hand side: a pivot one past the range
// stays in WORK. Their solvers (dgetrs, dsytrs, ...) are probed on their own.
[ 'gbcon', 'gbrfs', 'gerfs', 'spcon', 'sprfs', 'sycon', 'sycon_3', 'sycon_rook', 'syrfs', 'la_gbrcond', 'la_gercond', 'la_syrcond' ].forEach( ( r ) => {
	NOT_TIGHT[ 'd' + r ] = { 'IPIV:above': 'IPIV permutes a vector in WORK, which is longer than N' };
});
[ 'gbcon', 'gbrfs', 'gerfs', 'hecon', 'hecon_3', 'hecon_rook', 'herfs', 'hpcon', 'hprfs', 'spcon', 'sprfs', 'sycon', 'sycon_3', 'sycon_rook', 'syrfs', 'la_gbrcond_c', 'la_gbrcond_x', 'la_gercond_c', 'la_gercond_x', 'la_hercond_c', 'la_hercond_x', 'la_syrcond_c', 'la_syrcond_x' ].forEach( ( r ) => {
	NOT_TIGHT[ 'z' + r ] = { 'IPIV:above': 'IPIV permutes a vector in WORK, which is longer than N' };
});

// dla_syrpvgrw and its complex twins read WORK(N+KP): one past the range is
// just past the end of WORK (2N long), where the probe puts no poison (a
// workspace is padded before only, CONVENTIONS W6).
[ 'dla_syrpvgrw', 'zla_herpvgrw', 'zla_syrpvgrw' ].forEach( ( r ) => {
	NOT_TIGHT[ r ] = { 'IPIV:above': 'WORK(N+KP) with KP one past the range is just past the end of WORK, where a workspace has no poison' };
});

// Pivot arrays whose entries are not free row numbers, with the reason: their
// recorded values are checked, but no entry is moved to an end of the range.
const STRUCTURED = {};
[ 'gttrs', 'gtts2', 'gtcon', 'gtrfs' ].forEach( ( r ) => {
	const why = 'a tridiagonal IPIV(I) is I or I+1 (B(I+1-IP+I) is read with one right-hand side), not any row';
	STRUCTURED[ 'd' + r ] = why;
	STRUCTURED[ 'z' + r ] = why;
});

// Input index arrays of which the routine reads fewer entries than their
// dimension: the count, an expression in the call's scalars or a function of
// the call (`at( name, k )` reads entry k of an array argument).
const PASSED_COUNT = {
	'IBLOCK': 'M',
	'INDEXW': 'M',
	// One entry per block: NSPLIT where it is an argument, else the last
	// eigenvalue's block number + 1.
	'ISPLIT': ( names, args, at ) => ( names.includes( 'nsplit' ) ? args[ names.indexOf( 'nsplit' ) ] : ( ( names.includes( 'IBLOCK' ) && names.includes( 'M' ) && args[ names.indexOf( 'M' ) ] > 0 ) ? at( 'IBLOCK', args[ names.indexOf( 'M' ) ] - 1 ) + 1 : null ) )
};

// Entries a routine never reads, by routine: the entry number (0-based) as an
// expression in the call's scalars.
const PASSED_SKIP = {
	// dlagts reads IN(1..N-1), the interchange flags; IN(N) is dlagtf's output.
	'dlagts': { 'IN': 'N - 1' },
	// IDXQ(NL+1) is overwritten before it is read (dlasd7.f:365).
	'dlasd7': { 'IDXQ': 'nl' }
};

/**
* Returns the strided positions of the entries of input index array `p` in a
* call: `dims[0]` entries (all from the offset when it cannot be evaluated),
* or the count `PASSED_COUNT` gives, less those `PASSED_SKIP` names.
*
* @private
*/
function entriesOf( p, args, names, i, routine ) {
	const x = args[ i ];
	const stride = args[ i + 1 ];
	const offset = args[ i + 2 ];
	if ( !isIntArray( x ) || typeof stride !== 'number' || typeof offset !== 'number' ) {
		return [];
	}
	const at = ( name, k ) => {
		const a = names.indexOf( name );
		return args[ a ][ args[ a + 2 ] + ( k * args[ a + 1 ] ) ];
	};
	const c = PASSED_COUNT[ p.fortran ];
	let n = null;
	if ( typeof c === 'function' ) {
		n = c( names, args, at );
	} else if ( typeof c === 'string' && names.includes( c ) ) {
		n = evalRange( c, names, args );
	}
	const sk = PASSED_SKIP[ routine ] && PASSED_SKIP[ routine ][ p.name ];
	const skipK = sk ? evalRange( sk, names, args ) : null;
	if ( n === null && p.dims && p.dims.length === 1 ) {
		n = evalRange( p.dims[ 0 ], names, args );
	}
	if ( typeof n !== 'number' || !( n >= 0 ) ) {
		n = ( stride > 0 ) ? Math.floor( ( x.length - offset - 1 ) / stride ) + 1 : 0;
	}
	const out = [];
	for ( let k = 0; k < n; k++ ) {
		const j = offset + ( k * stride );
		if ( j < 0 || j >= x.length ) {
			break;
		}
		if ( k !== skipK ) {
			out.push( j );
		}
	}
	return out;
}

/**
* Checks the values a recorded call passes in each input index array: tests
* that pass the reference's 1-based values pass N somewhere (the last pivot,
* the end of the last block).
*
* @private
*/
function checkInputs( inArrays, args, names, routine, pos, checked ) {
	const out = [];
	for ( const p of inArrays ) {
		const r = arrayRangeOf( routine, p, names );
		if ( !r ) {
			continue;
		}
		const lo = evalRange( r[ 0 ], names, args );
		const hi = evalRange( r[ 1 ], names, args );
		if ( lo === null || hi === null || hi < lo ) {
			continue;
		}
		const i = pos[ p.name ];
		const x = args[ i ];
		for ( const j of entriesOf( p, args, names, i, routine ) ) {
			const v = x[ j ];
			checked.add( p.name );
			if ( v === p.none || ( v >= lo && v <= hi ) || ( p.blocks && v < 0 && ~v >= lo && ~v <= hi ) ) {
				continue;
			}
			out.push( p.name + '[' + j + '] = ' + v + ' passed in, outside its declared range [' + lo + ', ' + hi + ']' + ( ( p.none === void 0 ) ? '' : ' (or ' + p.none + ')' ) );
			break;
		}
	}
	return out;
}

/**
* Returns whether the value just past `end` of `p`'s range must take the
* routine outside its storage.
*
* @private
* @param {string} routine - routine name
* @param {Object} p - spec parameter
* @param {string} end - `below` or `above`
* @returns {boolean} boolean
*/
function tightEnd( routine, p, end ) {
	if ( NOT_TIGHT[ routine ] && NOT_TIGHT[ routine ][ p.name + ':' + end ] ) {
		return false;
	}
	if ( p.fortran === 'IL' || p.fortran === 'IU' ) {
		// They select eigenvalues by count, not storage: `eigenOracle`.
		return false;
	}
	if ( LOWER.test( p.fortran ) ) {
		return end === 'below';
	}
	if ( UPPER.test( p.fortran ) ) {
		return end === 'above';
	}
	return true;
}

// Index arguments not probed, by routine, with the reason.
const EXEMPT = {
	'iparmq': { 'ilo': 'used only through IHI - ILO + 1, a size, which no base changes', 'ihi': 'used only through IHI - ILO + 1, a size, which no base changes' },
	'dlarre': { 'il': 'its W holds eigenvalues of a shifted representation, so the eigenvalue oracle does not apply; dlarre passes IL and IU to dlarrd, which is probed', 'iu': 'its W holds eigenvalues of a shifted representation, so the eigenvalue oracle does not apply; dlarre passes IL and IU to dlarrd, which is probed' },
	'dlaqz2': { 'k': 'the bulge position: its range depends on ISTARTM, IHI, QSTART and NQ together', 'qstart': 'the global index of Q\'s first column: its range depends on K and NQ', 'zstart': 'the global index of Z\'s first column: its range depends on K and NZ' },
	'zlaqz1': { 'k': 'the bulge position: its range depends on ISTARTM, IHI, QSTART and NQ together', 'qstart': 'the global index of Q\'s first column: its range depends on K and NQ', 'zstart': 'the global index of Z\'s first column: its range depends on K and NZ' }
};

/**
* Returns the declared `[lo, hi]` expressions of input index `p`.
*
* @private
* @param {string} routine - routine name
* @param {Object} p - spec parameter
* @param {Array<string>} names - strided argument names
* @returns {(Array|null)} range, or null when none is declared
*/
function rangeOf( routine, p, names ) {
	if ( p.fortran === 'IL' || p.fortran === 'IU' ) {
		// Widening IL..IU overflows W and Z, which hold IU-IL+1 entries: `eigenOracle`.
		return null;
	}
	const own = RANGES[ routine ] && RANGES[ routine ][ p.name ];
	if ( own ) {
		return own;
	}
	// The lower and upper index of a pair (ILO..IHI) are only widened: a
	// narrower range can make the call invalid (dgebak reads SCALE entries
	// outside ILO..IHI as row indices).
	if ( LOWER.test( p.fortran ) && PAIRS[ p.fortran ] ) {
		return [ '0', p.name ];
	}
	if ( !names.includes( 'N' ) ) {
		return null;
	}
	if ( UPPER.test( p.fortran ) && PAIRS[ p.fortran ] ) {
		return [ p.name, 'N - 1' ];
	}
	return DEFAULT_RANGE;
}

/**
* Evaluates a range expression with the call's scalars.
*
* @private
*/
function evalRange( expr, names, args ) {
	// An inout scalar (a length-1 array, dlasq3's N0) reads as its value.
	return evalSpec( expr, names, args.map( ( x ) => ( ( isIntArray( x ) && x.length === 1 ) ? x[ 0 ] : x ) ) );
}

// --- relocation ------------------------------------------------------------

function isIntArray( x ) {
	return x instanceof Int32Array || x instanceof Int16Array || x instanceof Int8Array || x instanceof Uint8Array || x instanceof Uint16Array || x instanceof Uint32Array;
}

function fillOf( x, fill ) {
	return isIntArray( x ) ? fill.int : fill.float;
}

/**
* Copies array `x` into poisoned storage. `map( i )` gives the new element
* index of old element `i`.
*
* @private
* @param {Collection} x - array (typed or complex)
* @param {number} n - new length in elements
* @param {Function} map - old element index → new element index
* @param {*} fill - poison value
* @returns {Object} `{ x, pad }`: the new array and its poison mask
*/
function copyInto( x, n, map, fill ) {
	const k = isComplexArray( x ) ? 2 : 1;
	const y = new x.constructor( n );
	const fy = flat( y );
	const fx = flat( x );
	const pad = new Uint8Array( n ).fill( 1 );
	fy.fill( fill );
	for ( let i = 0; i < x.length; i++ ) {
		const j = map( i );
		pad[ j ] = 0;
		for ( let c = 0; c < k; c++ ) {
			fy[ ( j * k ) + c ] = fx[ ( i * k ) + c ];
		}
	}
	return { 'x': y, 'pad': pad };
}

/**
* Relocates every array argument of a decoded call into poisoned storage.
*
* @private
* @param {Array} args - decoded strided arguments (modified in place)
* @param {Array<Object>} groups - spec argument groups (`layout`)
* @param {Object} fill - `{ float, int }` poison values
* @returns {Array<Object>} `{ at, pad, fill }` for each relocated array
*/
function relocate( args, groups, fill ) {
	const out = [];
	for ( const g of groups ) {
		const kind = kindOf( g );
		const x = args[ g.at ];
		if ( !g.names.length || !x || !( isComplexArray( x ) || ( ArrayBuffer.isView( x ) && !( x instanceof DataView ) ) ) ) {
			continue;
		}
		const len = x.length;
		if ( kind === 'plain' ) {
			// A length-1 array (an inout scalar, an output count): not storage.
			continue;
		}
		const P = len + 16;
		const f = fillOf( x, fill );
		if ( kind === 'matrix' ) {
			const s1 = args[ g.at + 1 ];
			const s2 = args[ g.at + 2 ];
			const o = args[ g.at + 3 ];
			let ld = 0;
			let col = false;
			if ( s1 === 1 && s2 > 1 ) {
				ld = s2;
				col = true;
			} else if ( s2 === 1 && s1 > 1 ) {
				ld = s1;
			}
			if ( ld > 0 ) {
				const nl = ld + GAP;
				const lines = Math.ceil( Math.max( 0, len - o ) / ld );
				const n = P + o + ( lines * nl ) + P;
				const r = copyInto( x, n, ( i ) => ( ( i < o ) ? P + i : P + o + ( Math.floor( ( i - o ) / ld ) * nl ) + ( ( i - o ) % ld ) ), f );
				args[ g.at ] = r.x;
				args[ g.at + ( col ? 2 : 1 ) ] = nl;
				args[ g.at + 3 ] = o + P;
				out.push( { 'at': g.at, 'pad': r.pad, 'fill': f } );
				continue;
			}
			const r = copyInto( x, len + ( 2 * P ), ( i ) => i + P, f );
			args[ g.at ] = r.x;
			args[ g.at + 3 ] = o + P;
			out.push( { 'at': g.at, 'pad': r.pad, 'fill': f } );
			continue;
		}
		// vector, workspace, packed (array, stride, offset); offsetScalar (array, offset).
		// A workspace is padded before only: a routine may size its blocking
		// from the workspace it gets (CONVENTIONS W6), and would use poison
		// after it as workspace.
		const oi = g.at + g.names.length - 1;
		const r = copyInto( x, len + ( ( kind === 'workspace' ) ? P : 2 * P ), ( i ) => i + P, f );
		args[ g.at ] = r.x;
		args[ oi ] += P;
		out.push( { 'at': g.at, 'pad': r.pad, 'fill': f } );
	}
	return out;
}

// --- one probe -------------------------------------------------------------

/**
* Runs `nd` on a call relocated into storage poisoned with `fill`.
*
* @private
* @returns {Object} `{ args, ret, err, pads }`
*/
function runPoisoned( nd, rec, groups, fill, set, ms ) {
	const args = rec.map( decode );
	if ( set ) {
		set( args );
	}
	const pads = relocate( args, groups, fill );
	let ret;
	let err = null;
	try {
		ret = bounded( nd, args, ms );
	} catch ( e ) {
		err = e;
	}
	return { 'args': args, 'ret': ret, 'err': err, 'pads': pads };
}

// First poison slot a run wrote, or null.
function padWrite( run, names ) {
	for ( const p of run.pads ) {
		const f = flat( run.args[ p.at ] );
		const k = isComplexArray( run.args[ p.at ] ) ? 2 : 1;
		for ( let j = 0; j < p.pad.length; j++ ) {
			if ( !p.pad[ j ] ) {
				continue;
			}
			for ( let c = 0; c < k; c++ ) {
				if ( !Object.is( f[ ( j * k ) + c ], p.fill ) ) {
					return names[ p.at ] + ' (poison slot ' + j + ' of ' + p.pad.length + ')';
				}
			}
		}
	}
	return null;
}

// First difference between two runs outside the poison, or null.
function runDiff( a, b, names, label ) {
	const padOf = new Map( a.pads.map( ( p ) => [ p.at, p.pad ] ) );
	for ( let i = 0; i < a.args.length; i++ ) {
		const x = a.args[ i ];
		const y = b.args[ i ];
		if ( !isArrayArg( x ) || Array.isArray( x ) ) {
			continue;
		}
		const fx = flat( x );
		const fy = flat( y );
		const k = isComplexArray( x ) ? 2 : 1;
		const pad = padOf.get( i );
		for ( let j = 0; j < fx.length; j++ ) {
			if ( pad && pad[ Math.floor( j / k ) ] ) {
				continue;
			}
			if ( !Object.is( fx[ j ], fy[ j ] ) ) {
				return names[ i ] + '[' + Math.floor( j / k ) + '] is ' + fx[ j ] + ' with NaN poison, ' + fy[ j ] + ' with ' + label;
			}
		}
	}
	if ( !a.args.includes( a.ret ) && !retEqual( a.ret, b.ret ) ) {
		return 'return value ' + JSON.stringify( a.ret ) + ' with NaN poison, ' + JSON.stringify( b.ret ) + ' with ' + label;
	}
	return null;
}

// Whether the module under probe returns INFO (a negative INFO rejects an argument).
const INFO_RETURN = { 'on': false };

function errText( e ) {
	return ( e instanceof CallTimeout ) ? 'did not return' : ( e.name + ': ' + String( e.message ).slice( 0, 160 ) );
}

/**
* Probes one call variant: returns a finding text, `'timeout'` when both
* runs time out, or null when the routine stayed inside its storage.
*
* @private
*/
function probe( nd, rec, groups, names, set, ms ) {
	const runs = FILL.map( ( f ) => runPoisoned( nd, rec, groups, f, set, ms ) );
	const a = runs[ 0 ];
	if ( runs.every( ( r ) => r.err instanceof CallTimeout ) ) {
		return 'timeout';
	}
	for ( let k = 1; k < runs.length; k++ ) {
		const b = runs[ k ];
		const label = 'poison ' + FILL[ k ].float;
		if ( a.err || b.err ) {
			if ( a.err && b.err && errText( a.err ) === errText( b.err ) ) {
				continue;
			}
			return 'reads outside its storage: with NaN poison ' + ( a.err ? errText( a.err ) : 'returned' ) + ', with ' + label + ' ' + ( b.err ? errText( b.err ) : 'returned' );
		}
		const d = runDiff( a, b, names, label );
		if ( d ) {
			return 'reads outside its storage: ' + d;
		}
	}
	if ( a.err ) {
		return ( a.err instanceof RangeError ) ? 'rejected: ' + errText( a.err ) : 'threw: ' + errText( a.err );
	}
	if ( INFO_RETURN.on && typeof a.ret === 'number' && a.ret < 0 ) {
		return 'rejected: info = ' + a.ret;
	}
	for ( const r of runs ) {
		const w = padWrite( r, names );
		if ( w ) {
			return 'writes outside its storage: ' + w;
		}
	}
	return null;
}

// --- eigenvalue index oracle ----------------------------------------------

// Relative tolerance between an eigenvalue found by index and the same one
// from `range = 'all'` (another algorithm path may round differently).
const EIG_TOL = 1e-8;

/**
* IL and IU select eigenvalues by their position in ascending order, so a
* misread base computes a neighboring eigenvalue rather than leaving the
* storage. For a routine that takes `range`, the call with `range = 'index'`
* and `il = iu = t` (t = 0 and N-1) must return, first in W, the eigenvalue at
* position t of the same call with `range = 'all'`. Vectors are not computed
* (`jobz = 'no-vectors'`) and the order is ascending (`order = 'entire'`).
*
* @private
* @returns {Array} `[ t, detail ]` for each target checked (detail null when it agreed)
*/
function eigenOracle( nd, rec, names, ms ) {
	const at = ( n ) => names.findIndex( ( x ) => x.toLowerCase() === n );
	const iRange = at( 'range' );
	const iW = names.findIndex( ( x ) => x === 'W' || x === 'w' );
	const iL = at( 'il' );
	const iU = at( 'iu' );
	const iN = names.indexOf( 'N' );
	if ( iRange < 0 || iW < 0 || iL < 0 || iU < 0 || iN < 0 ) {
		return [];
	}
	const N = rec[ iN ].v;
	if ( !( N >= 2 ) ) {
		return [];
	}
	const prep = ( range, t ) => {
		const args = rec.map( decode );
		args[ iRange ] = range;
		if ( t !== null ) {
			args[ iL ] = t;
			args[ iU ] = t;
		}
		const iJ = at( 'jobz' );
		if ( iJ >= 0 && args[ iJ ] === 'compute-vectors' ) {
			args[ iJ ] = 'no-vectors';
		}
		const iA = at( 'abstol' );
		if ( iA >= 0 ) {
			args[ iA ] = 0.0;
		}
		const iO = at( 'order' );
		if ( iO >= 0 && typeof args[ iO ] === 'string' ) {
			args[ iO ] = 'entire';
		}
		return args;
	};
	const wAt = ( args, k ) => args[ iW ][ args[ iW + 2 ] + ( k * args[ iW + 1 ] ) ];
	const all = prep( 'all', null );
	try {
		const info = bounded( nd, all, ms );
		if ( typeof info === 'number' && info !== 0 ) {
			return [];
		}
	} catch ( e ) {
		return [];
	}
	const iM = names.findIndex( ( x ) => x === 'm' || x === 'M' );
	if ( iM >= 0 && isArrayArg( all[ iM ] ) && all[ iM ][ 0 ] !== N ) {
		// Not a full computation (a workspace query).
		return [];
	}
	let scale = 0;
	for ( let k = 0; k < N; k++ ) {
		scale = Math.max( scale, Math.abs( wAt( all, k ) ) );
	}
	if ( !Number.isFinite( scale ) ) {
		return [];
	}
	const out = [];
	for ( const t of [ 0, N - 1 ] ) {
		const one = prep( 'index', t );
		try {
			const info = bounded( nd, one, ms );
			if ( typeof info === 'number' && info < 0 ) {
				out.push( [ t, 'il = iu = ' + t + ' rejected: info = ' + info ] );
				continue;
			}
			if ( typeof info === 'number' && info !== 0 ) {
				continue;
			}
		} catch ( e ) {
			out.push( [ t, 'il = iu = ' + t + ' threw ' + errText( e ) ] );
			continue;
		}
		const m = ( iM >= 0 && isArrayArg( one[ iM ] ) ) ? one[ iM ][ 0 ] : 1;
		if ( m !== 1 ) {
			out.push( [ t, 'il = iu = ' + t + ' found ' + m + ' eigenvalues, not 1' ] );
			continue;
		}
		const got = wAt( one, 0 );
		const want = wAt( all, t );
		// A misread base returns a neighbor. An approximate eigenvalue (a
		// coarse tolerance, dlarrd's RELTOL) still lies closer to its own.
		let nearest = t;
		for ( let k = 0; k < N; k++ ) {
			if ( Math.abs( got - wAt( all, k ) ) < Math.abs( got - wAt( all, nearest ) ) ) {
				nearest = k;
			}
		}
		const ok = Math.abs( got - want ) <= EIG_TOL * Math.max( scale, 1e-300 ) || wAt( all, nearest ) === want;
		out.push( [ t, ok ? null : 'il = iu = ' + t + ' returned eigenvalue ' + got + '; with range = \'all\' eigenvalue ' + t + ' is ' + want + ( ( t > 0 ) ? ' (eigenvalue ' + ( t - 1 ) + ' is ' + wAt( all, t - 1 ) + ')' : ' (eigenvalue 1 is ' + wAt( all, 1 ) + ')' ) ] );
	}
	return out;
}

// --- eigenvector selection oracle (DOL, DOU) -------------------------------

// Smallest |<z, z_full>| between unit eigenvectors that counts as the same
// one (a partial computation refines it to another accuracy).
const VEC_DOT = 0.9;

/**
* DOL and DOU select, by number, the eigenvectors dlarrv and zlarrv compute,
* so a misread base computes a neighboring eigenvector and stays inside the
* storage (the columns DOL-1 and DOU+1 are scratch). The call with
* `dol = dou = t` (t = 0 and M-1) must leave in column t of Z a unit vector
* parallel to column t of the same call with `dol = 0, dou = M-1`, and no
* such vector in the neighboring columns.
*
* @private
* @returns {Array} `[ t, detail ]` for each target checked (detail null when it agreed)
*/
function vectorOracle( nd, rec, names, ms ) {
	const iL = names.indexOf( 'dol' );
	const iU = names.indexOf( 'dou' );
	const iM = names.indexOf( 'M' );
	const iN = names.indexOf( 'N' );
	const iZ = names.indexOf( 'Z' );
	if ( iL < 0 || iU < 0 || iM < 0 || iN < 0 || iZ < 0 ) {
		return [];
	}
	const N = rec[ iN ].v;
	const M = rec[ iM ].v;
	if ( !( M >= 2 ) || !( N >= M ) ) {
		return [];
	}
	const run = ( lo, hi ) => {
		const args = rec.map( decode );
		args[ iL ] = lo;
		args[ iU ] = hi;
		const info = bounded( nd, args, ms );
		return ( typeof info === 'number' && info !== 0 ) ? null : args;
	};
	// Column k of Z as [ re, im ] pairs (im = 0 for real Z).
	const col = ( args, k ) => {
		const z = args[ iZ ];
		const f = flat( z );
		const c = isComplexArray( z ) ? 2 : 1;
		const out = [];
		for ( let i = 0; i < N; i++ ) {
			const j = ( args[ iZ + 3 ] + ( i * args[ iZ + 1 ] ) + ( k * args[ iZ + 2 ] ) ) * c;
			out.push( [ f[ j ], ( c === 2 ) ? f[ j + 1 ] : 0 ] );
		}
		return out;
	};
	const dot = ( x, y ) => {
		let re = 0;
		let im = 0;
		for ( let i = 0; i < x.length; i++ ) {
			re += ( x[ i ][ 0 ] * y[ i ][ 0 ] ) + ( x[ i ][ 1 ] * y[ i ][ 1 ] );
			im += ( x[ i ][ 0 ] * y[ i ][ 1 ] ) - ( x[ i ][ 1 ] * y[ i ][ 0 ] );
		}
		return Math.sqrt( ( re * re ) + ( im * im ) );
	};
	let all;
	try {
		all = run( 0, M - 1 );
	} catch ( e ) {
		return [];
	}
	if ( !all ) {
		return [];
	}
	const out = [];
	for ( const t of [ 0, M - 1 ] ) {
		const want = col( all, t );
		if ( Math.abs( Math.sqrt( dot( want, want ) ) - 1 ) > 1e-6 ) {
			// Not a unit eigenvector in the full computation: nothing to compare.
			continue;
		}
		let one;
		try {
			one = run( t, t );
		} catch ( e ) {
			out.push( [ t, 'dol = dou = ' + t + ' threw ' + errText( e ) ] );
			continue;
		}
		if ( !one ) {
			continue;
		}
		// Column k holds eigenvector k: a unit vector parallel to column k of
		// the full computation.
		const holds = ( k ) => {
			const x = col( one, k );
			const nrm = Math.sqrt( dot( x, x ) );
			const d = ( nrm > 0 ) ? dot( x, col( all, k ) ) / nrm : 0;
			return [ Math.abs( nrm - 1 ) <= 1e-6 && d >= VEC_DOT, nrm, d ];
		};
		const h = holds( t );
		if ( !h[ 0 ] ) {
			out.push( [ t, 'dol = dou = ' + t + ' left in column ' + t + ' of Z a vector of norm ' + h[ 1 ] + ' whose |cosine| with eigenvector ' + t + ' (dol = 0, dou = M-1) is ' + h[ 2 ] ] );
			continue;
		}
		// No other: a misread DOL or DOU alone widens the selection.
		const extra = [ t - 1, t + 1 ].filter( ( k ) => k >= 0 && k < M && holds( k )[ 0 ] );
		out.push( [ t, extra.length ? 'dol = dou = ' + t + ' also computed eigenvector ' + extra.join( ' and ' ) : null ] );
	}
	return out;
}

// --- module ----------------------------------------------------------------

// Spread recorded calls over the whole set, capped at MAX_CALLS.
function sample( recs ) {
	if ( recs.length <= MAX_CALLS ) {
		return recs;
	}
	const out = [];
	for ( let i = 0; i < MAX_CALLS; i++ ) {
		out.push( recs[ Math.floor( i * recs.length / MAX_CALLS ) ] );
	}
	return out;
}

function scalarOf( args, i ) {
	const x = args[ i ];
	return ( typeof x === 'number' ) ? x : ( ( isArrayArg( x ) && x.length >= 1 ) ? x[ 0 ] : null );
}

/**
* Probes one module.
*
* @param {string} dir - module directory (lib/<pkg>/<routine>)
* @param {Object} [options] - `{ recs }`: recorded calls (harness self-tests)
* @returns {Promise<Object>} report
*/
async function probeModule( dir, options ) {
	const opts = Object.assign( { 'recs': null }, options );
	const routine = path.basename( dir );
	const report = { 'routine': routine, 'indices': [], 'recorded': 0, 'calls': 0, 'probes': 0, 'findings': [], 'unprobed': [], 'skipped': {} };
	const skip = ( why ) => {
		report.skipped[ why ] = ( report.skipped[ why ] || 0 ) + 1;
	};
	const spec = specLib.load( routine );
	const idx = ( spec && Array.isArray( spec.params ) ) ? spec.params.filter( ( p ) => p.index ) : [];
	const arrays = ( spec && Array.isArray( spec.params ) ) ? spec.params.filter( ( p ) => p.base === 0 && p.dims && p.dtype === 'int32' && ( p.intent === 'out' || p.intent === 'inout' ) ) : [];
	const inArrays = ( spec && Array.isArray( spec.params ) ) ? spec.params.filter( ( p ) => p.base === 0 && p.dims && p.dtype === 'int32' && p.intent === 'in' ) : [];
	report.indices = idx.map( ( p ) => p.name );
	report.arrays = arrays.map( ( p ) => p.name );
	report.inArrays = inArrays.map( ( p ) => p.name );
	if ( !idx.length && !arrays.length && !inArrays.length ) {
		return report;
	}
	const file = path.join( dir, 'lib', 'strided.js' );
	if ( !fs.existsSync( file ) ) {
		report.error = 'no strided.js';
		return report;
	}
	const nd = ( await import( pathToFileURL( file ).href ) ).default;
	INFO_RETURN.on = Boolean( spec.returns && spec.returns.kind === 'info' );
	const groups = layout( spec );
	const names = specLib.base( spec );
	const have = paramNames( nd );
	if ( have.join( ',' ).toLowerCase() !== names.join( ',' ).toLowerCase() ) {
		report.error = 'strided.js parameters (' + have.join( ', ' ) + ') differ from the spec projection (' + names.join( ', ' ) + ')';
		return report;
	}
	const pos = {};
	idx.concat( arrays, inArrays ).forEach( ( p ) => {
		pos[ p.name ] = names.indexOf( p.name );
		if ( pos[ p.name ] < 0 ) {
			report.error = 'index `' + p.name + '` is not a strided.js argument';
		}
	});
	if ( report.error ) {
		return report;
	}
	const pivots = inArrays.filter( ( p ) => PIVOTS.test( p.fortran ) && !STRUCTURED[ routine ] );
	const inChecked = new Set();
	const inputs = idx.filter( ( p ) => ( p.intent === 'in' || p.intent === 'inout' ) && !( EXEMPT[ routine ] && EXEMPT[ routine ][ p.name ] ) );
	const outputs = idx.filter( ( p ) => p.intent === 'out' || p.intent === 'inout' );
	inputs.forEach( ( p ) => {
		if ( !rangeOf( routine, p, names ) && p.fortran !== 'IL' && p.fortran !== 'IU' ) {
			report.findings.push( { 'param': p.name, 'detail': 'no declared probe range (add one to RANGES in test/harness/index-probe.js)' } );
		}
	});
	const recs = opts.recs || record( dir, routine );
	report.recorded = recs.length;
	const started = Date.now();
	const probed = new Set();
	const arrChecked = new Set();
	const inside = new Set();
	const outside = new Set();
	const baseFn = ( await import( pathToFileURL( path.join( dir, 'lib', 'base.js' ) ).href ) ).default;
	const seen = new Set();
	const find = ( param, detail, rec ) => {
		const key = param + '\u0000' + detail.replace( /\[\d+\]|slot \d+ of \d+|-?\d+(\.\d+)?(e[-+]?\d+)?/g, '#' );
		if ( seen.has( key ) || report.findings.length >= 20 ) {
			return;
		}
		seen.add( key );
		report.findings.push( { 'param': param, 'detail': detail, 'call': describeShort( rec, names ) } );
	};
	for ( const rec of sample( recs ) ) {
		if ( rec.length !== names.length ) {
			skip( 'argument count differs from the spec' );
			continue;
		}
		const args0 = rec.map( decode );
		// Index arrays the call wrote: in their declared range.
		if ( arrays.length ) {
			const after = rec.map( decode );
			let ok = true;
			try {
				bounded( nd, after, 60000 );
			} catch ( e ) {
				ok = false;
			}
			if ( ok ) {
				checkArrays( arrays, args0, after, names, routine, pos, arrChecked ).forEach( ( d ) => find( d.replace( /\[.*/, '' ), 'wrote ' + d, rec ) );
			}
		}
		// Index arrays the call passes in: in their declared range.
		checkInputs( inArrays, args0, names, routine, pos, inChecked ).forEach( ( d ) => find( d.replace( /\[.*/, '' ), d, rec ) );
		if ( !idx.length && !pivots.length ) {
			report.calls += 1;
			continue;
		}
		// The recorded call itself, relocated: the reference point. A call
		// that already reads outside its storage cannot be probed.
		if ( Date.now() - started > MODULE_MS ) {
			skip( 'module time budget spent' );
			continue;
		}
		const t0 = Date.now();
		const base = probe( nd, rec, groups, names, null, 60000 );
		const took = Date.now() - t0;
		if ( took > SLOW_MS ) {
			// Each probe costs about as much again: probe the smaller calls.
			skip( 'recorded call too slow to probe' );
			continue;
		}
		const ms = Math.max( 1000, 20 * took );
		if ( base !== null ) {
			if ( /^(reads|writes) outside/.test( base ) ) {
				// The test's own call, moved to an offset in poisoned storage:
				// an offset or stride the routine ignores (dgerfs's WORK, ticket 0098).
				find( '(recorded call)', 'the recorded call itself ' + base, rec );
			} else {
				skip( ( base === 'timeout' ) ? 'recorded call did not return' : 'recorded call: ' + base.replace( /\[\d+\].*/, '' ) );
			}
			continue;
		}
		report.calls += 1;
		// Pivot arrays: every entry at either end of the range must keep the
		// call inside its storage, and one past the upper end must leave it
		// (on at least one call).
		for ( const p of pivots ) {
			const r = arrayRangeOf( routine, p, names );
			const i = pos[ p.name ];
			const at = entriesOf( p, args0, names, i, routine );
			const lo = r ? evalRange( r[ 0 ], names, args0 ) : null;
			const hi = r ? evalRange( r[ 1 ], names, args0 ) : null;
			if ( lo === null || hi === null || hi < lo || !at.length ) {
				continue;
			}
			const setTo = ( t ) => ( args ) => {
				for ( const j of at ) {
					args[ i ][ j ] = ( p.blocks && args[ i ][ j ] < 0 ) ? ~t : t;
				}
			};
			for ( const t of new Set( [ lo, hi ] ) ) {
				const res = probe( nd, rec, groups, names, setTo( t ), ms );
				report.probes += 1;
				if ( res === 'timeout' ) {
					skip( p.name + ' = ' + t + ': did not return' );
					continue;
				}
				probed.add( p.name + ( ( t === lo ) ? ':lo' : ':hi' ) );
				if ( t === hi ) {
					probed.add( p.name + ':hi' );
				}
				if ( res !== null ) {
					find( p.name, 'every entry of ' + p.name + ' = ' + t + ' (declared range [' + lo + ', ' + hi + ']): ' + res, rec );
				}
			}
			if ( !( NOT_TIGHT[ routine ] && NOT_TIGHT[ routine ][ p.name + ':above' ] ) ) {
				const res = probe( baseFn, rec, groups, names, setTo( hi + 1 ), ms );
				report.probes += 1;
				if ( res === null ) {
					inside.add( p.name + ':above' );
				} else if ( res !== 'timeout' ) {
					outside.add( p.name + ':above' );
				}
			}
		}
		// Outputs: in the declared range after the call.
		if ( outputs.length ) {
			const run = runPoisoned( nd, rec, groups, FILL[ 1 ], null, ms );
			outputs.forEach( ( p ) => {
				const r = ( OUT_RANGES[ routine ] && OUT_RANGES[ routine ][ p.name ] ) || DEFAULT_OUT;
				const lo = evalRange( r[ 0 ], names, args0 );
				const hi = evalRange( r[ 1 ], names, args0 );
				const v = scalarOf( run.args, pos[ p.name ] );
				if ( lo === null || hi === null || hi < lo || typeof v !== 'number' || run.err ) {
					return;
				}
				probed.add( p.name + ':out' );
				if ( ( v < lo || v > hi ) && !( r[ 2 ] || [] ).includes( v ) ) {
					find( p.name, 'returned ' + p.name + ' = ' + v + ', outside its declared range [' + lo + ', ' + hi + ']', rec );
				}
			});
		}
		// IL and IU: the eigenvalue oracle.
		if ( inputs.some( ( p ) => p.fortran === 'IL' ) ) {
			eigenOracle( nd, rec, names, ms ).forEach( ( r ) => {
				probed.add( 'eig:' + ( ( r[ 0 ] === 0 ) ? 'first' : 'last' ) );
				if ( r[ 1 ] ) {
					find( 'il', r[ 1 ], rec );
				}
			});
		}
		// DOL and DOU: the eigenvector oracle.
		if ( inputs.some( ( p ) => p.fortran === 'DOL' ) ) {
			vectorOracle( nd, rec, names, ms ).forEach( ( r ) => {
				probed.add( 'vec:' + ( ( r[ 0 ] === 0 ) ? 'first' : 'last' ) );
				if ( r[ 1 ] ) {
					find( 'dol', r[ 1 ], rec );
				}
			});
		}
		// Inputs: each end of the declared range.
		for ( const p of inputs ) {
			const r = rangeOf( routine, p, names );
			if ( !r ) {
				continue;
			}
			const lo = evalRange( r[ 0 ], names, args0 );
			const hi = evalRange( r[ 1 ], names, args0 );
			if ( lo === null || hi === null || hi < lo ) {
				skip( p.name + ': empty or unevaluable range' );
				continue;
			}
			// Just outside the range, through base.js (strided.js would reject
			// the value): the routine must leave its storage.
			for ( const [ end, v ] of [ [ 'below', lo - 1 ], [ 'above', hi + 1 ] ] ) {
				if ( !tightEnd( routine, p, end ) || outside.has( p.name + ':' + end ) ) {
					continue;
				}
				const i = pos[ p.name ];
				const set = ( args ) => {
					if ( typeof args[ i ] === 'number' ) {
						args[ i ] = v;
					} else {
						args[ i ][ 0 ] = v;
					}
				};
				const res = probe( baseFn, rec, groups, names, set, ms );
				report.probes += 1;
				if ( res === null ) {
					inside.add( p.name + ':' + end );
				} else if ( res !== 'timeout' ) {
					outside.add( p.name + ':' + end );
				}
			}
			for ( const v of new Set( [ lo, hi ] ) ) {
				const i = pos[ p.name ];
				const set = ( args ) => {
					if ( typeof args[ i ] === 'number' ) {
						args[ i ] = v;
					} else {
						args[ i ][ 0 ] = v;
					}
				};
				const res = probe( nd, rec, groups, names, set, ms );
				report.probes += 1;
				if ( res === 'timeout' ) {
					skip( p.name + ' = ' + v + ': did not return' );
					continue;
				}
				probed.add( p.name + ( ( v === lo ) ? ':lo' : ':hi' ) );
				if ( v === hi ) {
					probed.add( p.name + ':hi' );
				}
				if ( res !== null ) {
					find( p.name, p.name + ' = ' + v + ' (declared range [' + lo + ', ' + hi + ']): ' + res, rec );
				}
			}
		}
	}
	inputs.forEach( ( p ) => {
		[ 'below', 'above' ].forEach( ( end ) => {
			const k = p.name + ':' + end;
			if ( inside.has( k ) && !outside.has( k ) ) {
				report.findings.push( { 'param': p.name, 'detail': p.name + ' just ' + end + ' its declared range stays inside the storage on every probed call: the routine reads it with another base than the spec\'s (' + p.base + '), or the range in test/harness/index-probe.js is wrong' } );
			}
		});
		[ 'lo', 'hi' ].forEach( ( end ) => {
			if ( rangeOf( routine, p, names ) && !probed.has( p.name + ':' + end ) ) {
				report.unprobed.push( p.name + ':' + end );
			}
		});
	});
	if ( inputs.some( ( p ) => p.fortran === 'IL' ) ) {
		[ 'first', 'last' ].forEach( ( e ) => {
			if ( !probed.has( 'eig:' + e ) ) {
				report.unprobed.push( 'il/iu:' + e + ' eigenvalue' );
			}
		});
	}
	if ( inputs.some( ( p ) => p.fortran === 'DOL' ) ) {
		[ 'first', 'last' ].forEach( ( e ) => {
			if ( !probed.has( 'vec:' + e ) ) {
				report.unprobed.push( 'dol/dou:' + e + ' eigenvector' );
			}
		});
	}
	pivots.forEach( ( p ) => {
		if ( inside.has( p.name + ':above' ) && !outside.has( p.name + ':above' ) ) {
			report.findings.push( { 'param': p.name, 'detail': 'every entry of ' + p.name + ' just above its declared range stays inside the storage on every probed call: the routine reads it with another base than the spec\'s (0), or the range in test/harness/index-probe.js is wrong' } );
		}
		if ( arrayRangeOf( routine, p, names ) ) {
			[ 'lo', 'hi' ].forEach( ( end ) => {
				if ( !probed.has( p.name + ':' + end ) ) {
					report.unprobed.push( p.name + ':' + end );
				}
			});
		}
	});
	inArrays.forEach( ( p ) => {
		if ( !arrayRangeOf( routine, p, names ) ) {
			report.unchecked = ( report.unchecked || [] ).concat( p.name );
		} else if ( !inChecked.has( p.name ) ) {
			report.unprobed.push( p.name + ':passed' );
		}
	});
	arrays.forEach( ( p ) => {
		if ( !arrayRangeOf( routine, p, names ) ) {
			report.unchecked = ( report.unchecked || [] ).concat( p.name );
		} else if ( !arrChecked.has( p.name ) ) {
			report.unprobed.push( p.name + ':written' );
		}
	});
	outputs.forEach( ( p ) => {
		if ( p.intent === 'out' && !probed.has( p.name + ':out' ) ) {
			report.unprobed.push( p.name + ':out' );
		}
	});
	return report;
}

// Short description of a recorded call: its scalar arguments.
function describeShort( rec, names ) {
	return rec.map( ( e, i ) => ( ( 'v' in e && ( typeof e.v === 'number' || typeof e.v === 'string' ) ) ? names[ i ] + '=' + JSON.stringify( e.v ) : null ) ).filter( Boolean ).join( ' ' );
}

export { probeModule, relocate, RANGES };
