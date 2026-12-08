#!/usr/bin/env node
'use strict';

// Repairs broken JSDoc summaries (lint rule jsdoc-summary) on the exported
// function of base.js, strided.js and <routine>.js, and on lib/index.js's
// module JSDoc.
//
// - `@license` tag where the summary belongs: the tag line goes, the summary
//   goes in its place.
// - A first sentence that ends mid-statement ("…operations:."): the first
//   paragraph is replaced by the summary.
// - A first sentence with no closing period: the period is added.
//
// - A first sentence cut off mid-statement ("…using the.", "A := alpha.",
//   "…equations." before a dropped formula): the first paragraph is replaced by
//   the summary.
//
// Two mechanical repairs run first, on text the translation left damaged
// (ticket 0159):
//
// - A period a codemod put at the end of a wrapped line, where the sentence
//   goes on lowercase on the next line ("…using partial.\n* pivoting…"): the
//   period goes, which restores the whole sentence.
// - Fortran `*` that a markdown pass turned into `_` (`A__T_x = b`,
//   `alpha_A_x`), in any comment line outside code spans: back to Unicode math
//   (`Aᵀ·x = b`, `α·A·x`).
//
// The summary is the routine's curated one-liner in
// data/descriptions.generated.json (bin/gen-descriptions.js), which exists
// because these sentences were truncated upstream. strided.js gets
// ", using alternative indexing semantics" as elsewhere in the corpus.
//
// Usage: node bin/codemod-spec/summaries.cjs [routine ...]

var fs = require( 'fs' );
var path = require( 'path' );
var H = require( '../../lint/lib/doc-health.cjs' );

var ROOT = path.join( __dirname, '..', '..' );
var DESCRIPTIONS = JSON.parse( fs.readFileSync( path.join( ROOT, 'data', 'descriptions.generated.json' ), 'utf8' ) );

function summaryFor( routine, file ) {
	var d = DESCRIPTIONS[ routine ];
	if ( !d ) {
		return null;
	}
	d = d.replace( /[.\s]+$/, '' );
	if ( path.basename( file ) === 'strided.js' ) {
		d += ', using alternative indexing semantics';
	}
	return d + '.';
}

// Returns the target comment's text in `src`, or null.
function targetComment( src, file ) {
	var first;
	var body;
	var m;
	var name;
	if ( path.basename( file ) === 'index.js' ) {
		// The module JSDoc sits above the first statement; a later inline type
		// cast (`/** @type {…} */ ( fn )`) is not it.
		body = src.replace( /^\/\*\*[\s\S]*?@license[\s\S]*?\*\//, '' );
		first = body.search( /^(import|export|var|const|let|function|setReadOnly)\b/m );
		m = body.match( /\/\*\*(?:(?!\*\/)[\s\S])*\*\// );
		return ( m && ( first < 0 || m.index < first ) ) ? m[ 0 ] : null;
	}
	name = ( /export\s+default\s+(\w+)\s*;/.exec( src ) || [] )[ 1 ];
	if ( !name ) {
		return null;
	}
	m = new RegExp( '(\\/\\*\\*(?:(?!\\*\\/)[\\s\\S])*\\*\\/)\\s*function\\s+' + name + '\\s*\\(' ).exec( src );
	return m ? m[ 1 ] : null;
}

// A comment line's Fortran operators that a markdown pass mangled into `_`.
var MANGLED = H.MANGLED;
var GREEK = { 'alpha': 'α', 'beta': 'β', 'lambda': 'λ' };
var SUP = { 'T': 'ᵀ', 'H': 'ᴴ' };

function unmangleText( seg ) {
	return seg
		.replace( /(\*\*|\*_|\^|__)([TH])(?![A-Za-z0-9])/g, function sup( m, op, c ) {
			return SUP[ c ];
		})
		.replace( /(\*\*|\^)\(-1\)/g, '⁻¹' )
		.replace( /(?<![A-Za-z0-9])(alpha|beta|lambda)(?![A-Za-z0-9])/g, function greek( m ) {
			return GREEK[ m ];
		})
		.replace( /(?<=[\p{L}\p{N})])_(?=[\p{L}(])/gu, '·' )
		.replace( / _ /g, ' · ' )
		.replace( /(?<=[\p{L}\p{N})ᵀᴴ])\s*\*\s*(?=[\p{L}\p{N}(])/gu, '·' );
}

// In a code span only `__T` / `*_T` is surely mangled; such a span is Fortran,
// so its other `_` between operands were `*` too.
var MANGLED_CODE = /[A-Za-z)](__|\*_)[TH]\b/;

function unmangleCode( span ) {
	if ( !MANGLED_CODE.test( span ) ) {
		return span;
	}
	return span.replace( /(__|\*_)([TH])\b/g, '**$2' ).replace( /(?<=[A-Za-z0-9)])_(?=[A-Za-z(])/g, '*' );
}

// Repairs mangled operators on one comment line, outside code spans; keeps
// the columns of an aligned display line by padding its first gap.
function unmangleLine( line ) {
	var parts;
	var out;
	var gap;
	var d;
	if ( !/^\s*\*/.test( line ) || /^\s*\*\s*@/.test( line ) ) {
		return line;
	}
	parts = line.split( /(`[^`]*`)/ );
	if ( !parts.some( function hit( p, i ) {
		return ( i % 2 === 0 ) ? MANGLED.test( p ) : MANGLED_CODE.test( p );
	}) ) {
		return line;
	}
	out = parts.map( function fix( p, i ) {
		return ( i % 2 === 0 ) ? unmangleText( p ) : unmangleCode( p );
	}).join( '' );
	d = line.length - out.length;
	gap = /\S( {2,})\S/.exec( out );
	if ( d > 0 && gap && ( out.match( /\S {2,}\S/g ) || [] ).length >= 3 ) {
		out = out.slice( 0, gap.index + 1 ) + ' '.repeat( d ) + out.slice( gap.index + 1 );
	}
	return out;
}

function unmangle( src ) {
	var inComment = false;
	return src.split( '\n' ).map( function each( line ) {
		var out = line;
		if ( /^\s*\/\*/.test( line ) ) {
			inComment = true;
		}
		if ( inComment ) {
			// The comment's own `*` line prefix, mangled into `_`.
			out = unmangleLine( line.replace( /^_(?= |$)/, '*' ) );
		}
		if ( /\*\/\s*$/.test( line ) ) {
			inComment = false;
		}
		return out;
	}).join( '\n' );
}

// Writes the Fortran math of the summary paragraph (`A**T*x`, `alpha*A`) in
// Unicode, outside code spans, as the curated summaries are.
function unicodeSummary( comment ) {
	var lines = comment.split( '\n' );
	var i;
	for ( i = 1; i < lines.length; i++ ) {
		if ( /^\s*\*\s*$/.test( lines[ i ] ) || /^\s*\*\s*@/.test( lines[ i ] ) || /\*\/\s*$/.test( lines[ i ] ) ) {
			break;
		}
		lines[ i ] = lines[ i ].replace( /^(\s*\*\s?)(.*)$/, function each( m, lead, text ) {
			return lead + text.split( /(`[^`]*`)/ ).map( function fix( p, j ) {
				if ( j % 2 || !/\*\*[TH]\b|[\w)]\s?\*\s?[\w(]|\w\^[TH]\b/.test( p ) ) {
					return p;
				}
				return unmangleText( p ).replace( /(?<=[\p{L}\p{N})ᵀᴴ])\s*\*\s*(?=[\p{L}\p{N}(])/gu, '·' );
			}).join( '' );
		});
	}
	return lines.join( '\n' );
}

// Drops a period a codemod put at the end of a wrapped line of the first
// paragraph where the sentence goes on, lowercase, on the next line.
function joinStrayPeriods( comment ) {
	var lines = comment.split( '\n' );
	var i;
	for ( i = 1; i + 1 < lines.length; i++ ) {
		if ( /^\s*\*\s*$/.test( lines[ i ] ) || /^\s*\*\s*@/.test( lines[ i ] ) ) {
			break;
		}
		if ( /[^.]\.\s*$/.test( lines[ i ] ) && !/\b(e\.g|i\.e|etc|vs)\.\s*$/.test( lines[ i ] ) && /^\s*\*\s+([a-z]|[A-Z]+-by-[A-Z])/.test( lines[ i + 1 ] ) ) {
			lines[ i ] = lines[ i ].replace( /\.\s*$/, '' );
		}
	}
	return lines.join( '\n' );
}

function repair( comment, summary, problem ) {
	var lines = comment.split( '\n' );
	var i = 1;
	var end;
	if ( /@license/.test( problem ) ) {
		lines = lines.filter( function f( l ) {
			return !/^\s*\*\s*@license\b/.test( l );
		});
		while ( lines.length > 2 && /^\s*\*\s*$/.test( lines[ 1 ] ) ) {
			lines.splice( 1, 1 );
		}
		lines.splice( 1, 0, '* ' + summary, '*' );
		return lines.join( '\n' );
	}
	// First paragraph: lines 1..end-1 (until a blank `*` line, a tag, or the end).
	while ( i < lines.length && /^\s*\*\s*$/.test( lines[ i ] ) ) {
		i += 1;
	}
	end = i;
	while ( end < lines.length && !/^\s*\*\s*$/.test( lines[ end ] ) && !/^\s*\*\s*@/.test( lines[ end ] ) && !/\*\/\s*$/.test( lines[ end ] ) ) {
		end += 1;
	}
	if ( /ending in a period/.test( problem ) && end === i + 1 ) {
		lines[ i ] = lines[ i ].replace( /\s*$/, '.' );
		return lines.join( '\n' );
	}
	lines.splice( i, end - i, '* ' + summary );
	return lines.join( '\n' );
}

function main() {
	var only = process.argv.slice( 2 );
	var n = 0;
	var skipped = [];
	[ 'blas', 'lapack', 'arpack' ].forEach( function each( pkg ) {
		var base = path.join( ROOT, 'lib', pkg );
		fs.readdirSync( base ).forEach( function f( routine ) {
			if ( only.length && only.indexOf( routine ) < 0 ) {
				return;
			}
			[ 'index.js', 'base.js', 'strided.js', routine + '.js' ].forEach( function g( x ) {
				var file = path.join( base, routine, 'lib', x );
				var src;
				var comment;
				var problem;
				var summary;
				var fixed;
				var orig;
				if ( !fs.existsSync( file ) ) {
					return;
				}
				src = fs.readFileSync( file, 'utf8' );
				orig = src;
				src = unmangle( src );
				comment = targetComment( src, file );
				if ( comment ) {
					fixed = unicodeSummary( joinStrayPeriods( comment ) );
					problem = H.summaryProblem( H.parse( fixed.slice( 2, -2 ) ), routine );
					if ( problem && !/mangled/.test( problem ) ) {
						summary = summaryFor( routine, file );
						if ( !summary && !/ending in a period/.test( problem ) ) {
							skipped.push( path.relative( ROOT, file ) + ': ' + problem );
						} else {
							fixed = repair( fixed, summary, problem );
						}
					}
					src = src.replace( comment, function r() {
						return fixed;
					});
				}
				if ( src === orig ) {
					return;
				}
				fs.writeFileSync( file, src );
				n += 1;
			});
		});
	});
	console.log( 'summaries: rewrote ' + n + ' files' );
	if ( skipped.length ) {
		console.log( 'No curated summary for:\n  ' + skipped.join( '\n  ' ) );
		process.exitCode = 1;
	}
}

main();
