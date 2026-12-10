#!/usr/bin/env node
// Replace nested index-accessor closures in a base.js with direct indexing
// (ticket 0164, docs/performance-patterns.md pattern 8).
//
// Usage:
//   node bin/codemod-inline-accessors.mjs <base.js> <name>[,<name>...] [--check]
//
// An accessor is a nested `function name( p1[, p2] ) { return <expr>; }`.
//
// - 1-based linear form, `off + ( p1 - 1 ) * s1 [+ ( p2 - 1 ) * s2]`, optionally
//   wrapped as `ARR[ ... ]`: the definition becomes
//   `const oX = off - s1 [- s2];` (X: `off` without its `offset` prefix) and
//   each call `name( a, b )` becomes `oX + ( a * s1 ) + ( b * s2 )`, with a
//   literal `1` folded to the bare stride.
// - Any other single-expression body: each call is replaced by the body with
//   its parameters substituted (parenthesized unless they are simple).
//
// - A module-level helper that takes the array, strides and offset as
//   arguments, `function name( A, s1, s2, o, i, j[, val] )` whose body is
//   `return A[ o + ( i - 1 ) * s1 + ( j - 1 ) * s2 ]` (read),
//   `A[ ... ] = val` (store) or `return o + ...` (index): every call must pass
//   an offset `oX` declared as `const oX = ...;` in the caller. After that
//   declaration the codemod adds `const bX = oX - s1 - s2;` once per
//   (strides, offset) set, and rewrites each call to `A[ bX + ( i * s1 ) + ( j * s2 ) ]`,
//   `A[ ... ] = val;` or `bX + ...`. The helper and its JSDoc are removed.
//   A 0-based helper, `o + ( i * s1 ) + ( j * s2 )`, uses `bX` with the
//   ` - 1` dropped when both index arguments end in ` - 1`, and `oX` otherwise.
//
// Every index stays an exact integer, so results are bit-identical.

import fs from 'node:fs';

var argv = process.argv.slice( 2 );
var CHECK = argv.indexOf( '--check' ) >= 0;
argv = argv.filter( function keep( a ) {
	return a !== '--check';
});
if ( argv.length < 2 ) {
	console.error( 'usage: codemod-inline-accessors.mjs <base.js> <name>[,<name>...] [--check]' );
	process.exit( 2 );
}
var FILE = argv[ 0 ];
var NAMES = argv[ 1 ].split( ',' );

var src = fs.readFileSync( FILE, 'utf8' );
var orig = src;
var n;
for ( n of NAMES ) {
	src = ( new RegExp( '\\nfunction ' + n + '\\(' ).test( src ) ) ? helper( src, n ) : inline( src, n );
}
src = src.replace( /\n\/\/ FUNCTIONS \/\/\n\n+(?=\/\/ [A-Z]+ \/\/)/, '\n' );
if ( CHECK ) {
	process.exit( ( src === orig ) ? 0 : 1 );
}
fs.writeFileSync( FILE, src );

function simple( s ) {
	return /^[\w.]+$/.test( s );
}

function paren( s ) {
	return simple( s ) ? s : '( ' + s + ' )';
}

// Find the end of a balanced group starting at the open paren at `i`.
function closing( s, i ) {
	var depth = 0;
	var j;
	for ( j = i; j < s.length; j++ ) {
		if ( s[ j ] === '(' || s[ j ] === '[' ) {
			depth += 1;
		} else if ( s[ j ] === ')' || s[ j ] === ']' ) {
			depth -= 1;
			if ( depth === 0 ) {
				return j;
			}
		}
	}
	throw new Error( 'unbalanced parentheses at ' + i );
}

function splitArgs( s ) {
	var args = [];
	var depth = 0;
	var start = 0;
	var j;
	for ( j = 0; j < s.length; j++ ) {
		if ( s[ j ] === '(' || s[ j ] === '[' ) {
			depth += 1;
		} else if ( s[ j ] === ')' || s[ j ] === ']' ) {
			depth -= 1;
		} else if ( s[ j ] === ',' && depth === 0 ) {
			args.push( s.slice( start, j ).trim() );
			start = j + 1;
		}
	}
	args.push( s.slice( start ).trim() );
	return args;
}

function inline( text, name ) {
	var defRe = new RegExp( '(\\n\\t+/\\*\\*(?:(?!\\*/)[\\s\\S])*\\*/)?\\n(\\t+)function ' + name + '\\(\\s*([^)]*?)\\s*\\)\\s*\\{\\s*return\\s+([^;]+);\\s*\\}\\n' );
	var m = defRe.exec( text );
	var params;
	var body;
	var lin;
	var base;
	var indent;
	var callRe;
	var nestedRe;
	var out;
	var last;
	var c;
	var open;
	var end;
	var args;
	if ( !m ) {
		throw new Error( FILE + ': no single-expression nested function `' + name + '`' );
	}
	indent = m[ 2 ];
	params = m[ 3 ].split( /\s*,\s*/ );
	// Normalize to the house spacing, `( a )`, before substituting.
	body = m[ 4 ].trim().replace( /\((?=\S)/g, '( ' ).replace( /(?<=\S)\)/g, ' )' );
	lin = linear( body, params );
	if ( lin ) {
		base = 'o' + lin.off.replace( /^offset/, '' );
		if ( new RegExp( '\\b' + base + '\\b' ).test( text ) ) {
			throw new Error( FILE + ': `' + base + '` is already declared' );
		}
		text = text.slice( 0, m.index ) + '\n' + indent + '// 1-based ' + params.join( ', ' ) + ': ' + linearCall( lin, base, params ) + '\n' + indent + 'const ' + base + ' = ' + lin.off + lin.strides.map( function neg( s ) {
			return ' - ' + s;
		}).join( '' ) + ';\n' + text.slice( m.index + m[ 0 ].length );
	} else {
		text = text.slice( 0, m.index ) + text.slice( m.index + m[ 0 ].length );
	}

	// Replace call sites, innermost first by re-scanning until none remain.
	callRe = new RegExp( '(?<![\\w.])' + name + '\\(', 'g' );
	nestedRe = new RegExp( '(?<![\\w.])' + name + '\\(' );
	for ( ;; ) {
		out = '';
		last = 0;
		callRe.lastIndex = 0;
		c = callRe.exec( text );
		if ( !c ) {
			break;
		}
		while ( c ) {
			open = c.index + name.length;
			end = closing( text, open );
			args = splitArgs( text.slice( open + 1, end ) );
			if ( args.some( function has( a ) {
				return nestedRe.test( a );
			}) ) {
				// Nested call: leave for the next pass.
				callRe.lastIndex = end + 1;
				c = callRe.exec( text );
				continue;
			}
			if ( args.length !== params.length ) {
				throw new Error( FILE + ': `' + name + '` called with ' + args.length + ' arguments' );
			}
			out += text.slice( last, c.index ) + wrap( lin ? linearCall( lin, base, args ) : substitute( body, params, args ), text, c.index, end + 1 );
			last = end + 1;
			callRe.lastIndex = last;
			c = callRe.exec( text );
		}
		text = out + text.slice( last );
	}
	return text;
}

function substitute( body, params, args ) {
	var re = new RegExp( '\\b(' + params.join( '|' ) + ')\\b', 'g' );
	var expr = body.replace( re, function rep( p ) {
		return paren( args[ params.indexOf( p ) ] );
	});
	return expr;
}

// Parenthesize a replacement unless it is a single `ARR[ ... ]` read or its
// neighbors bind no tighter than its top-level `+` (exact integer sums
// reassociate freely).
function wrap( expr, text, from, to ) {
	var prev = text.slice( 0, from ).replace( /\s+$/, '' ).slice( -1 );
	var after = text.slice( to ).replace( /^\s+/, '' );
	if ( /^\w+\[/.test( expr ) && closing( expr, expr.indexOf( '[' ) ) === expr.length - 1 ) {
		return expr;
	}
	if ( /[[(,=+?:]/.test( prev ) && /^[\]),;+<>=?:-]/.test( after ) && !/^(\+\+|--)/.test( after ) ) {
		return expr;
	}
	return '( ' + expr + ' )';
}

// Recognize `[ARR[] off + ( p1 - 1 ) * s1 [+ ( p2 - 1 ) * s2] []]`.
function linear( body, params ) {
	var t = body.replace( /\s+/g, '' );
	var m = /^(?:(\w+)\[)?(\w+)((?:\+\(?\(\w+-1\)\*\w+\)?)+)(\]?)$/.exec( t );
	var terms;
	var strides = [];
	var order = [];
	var tm;
	var re = /\+\(?\((\w+)-1\)\*(\w+)\)?/g;
	if ( !m || ( !!m[ 1 ] !== !!m[ 4 ] ) ) {
		return null;
	}
	terms = m[ 3 ];
	while ( ( tm = re.exec( terms ) ) ) {
		order.push( params.indexOf( tm[ 1 ] ) );
		strides.push( tm[ 2 ] );
	}
	if ( order.length !== params.length || order.some( function bad( k, j ) {
		return k !== j;
	}) ) {
		return null;
	}
	return {
		'arr': m[ 1 ] || null,
		'off': m[ 2 ],
		'strides': strides
	};
}

function linearCall( lin, base, args ) {
	var expr = base + args.map( function term( a, j ) {
		if ( a === '1' ) {
			return ' + ' + lin.strides[ j ];
		}
		return ' + ( ' + paren( a ) + ' * ' + lin.strides[ j ] + ' )';
	}).join( '' );
	return lin.arr ? lin.arr + '[ ' + expr + ' ]' : expr;
}

// Module-level helper taking ( [A,] s1, s2, o, i, j[, val] ); see the header.
// `e - 1` at the top level of a sum (no lower-precedence operator): `e`; else null.
function minusOne( a ) {
	var m = /^(.*\S) - 1$/.exec( a );
	var depth = 0;
	var k;
	if ( !m || /[?:<>=|&,]/.test( m[ 1 ] ) ) {
		return null;
	}
	for ( k = 0; k < m[ 1 ].length; k++ ) {
		depth += ( m[ 1 ][ k ] === '(' || m[ 1 ][ k ] === '[' ) ? 1 : ( m[ 1 ][ k ] === ')' || m[ 1 ][ k ] === ']' ) ? -1 : 0;
		if ( depth < 0 ) {
			return null;
		}
	}
	return ( depth === 0 && !/^-/.test( m[ 1 ] ) ) ? m[ 1 ] : null;
}

function helper( text, name ) {
	var defRe = new RegExp( '(\\n/\\*\\*(?:(?!\\*/)[\\s\\S])*\\*/)?\\nfunction ' + name + '\\(\\s*([^)]*?)\\s*\\)\\s*\\{\\s*(return\\s+)?([^;]+);\\s*\\}\\n' );
	var m = defRe.exec( text );
	var callRe;
	var params;
	var bases;
	var shape;
	var body;
	var out;
	var last;
	var c;
	var open;
	var end;
	var args;
	var expr;
	var key;
	var ia;
	var ja;
	var useBase;
	var zero;
	var t;
	if ( !m ) {
		throw new Error( FILE + ': no single-statement module-level function `' + name + '`' );
	}
	params = m[ 2 ].split( /\s*,\s*/ );
	body = m[ 4 ].replace( /\s+/g, '' );
	t = /^(?:(\w+)\[)?(\w+)\+\(?\((\w+)-1\)\*(\w+)\)?\+\(?\((\w+)-1\)\*(\w+)\)?(?:\])?(?:=(\w+))?$/.exec( body );
	zero = false;
	if ( !t ) {
		// 0-based: off + ( i * s1 ) + ( j * s2 )
		t = /^(?:(\w+)\[)?(\w+)\+\(?(\w+)\*(\w+)\)?\+\(?(\w+)\*(\w+)\)?(?:\])?(?:=(\w+))?$/.exec( body );
		zero = true;
	}
	if ( !t ) {
		throw new Error( FILE + ': `' + name + '` is not a linear index helper' );
	}
	shape = {
		'arr': t[ 1 ] ? params.indexOf( t[ 1 ] ) : -1,
		'off': params.indexOf( t[ 2 ] ),
		'i': params.indexOf( t[ 3 ] ),
		's1': params.indexOf( t[ 4 ] ),
		'j': params.indexOf( t[ 5 ] ),
		's2': params.indexOf( t[ 6 ] ),
		'val': t[ 7 ] ? params.indexOf( t[ 7 ] ) : -1,
		'ret': !!m[ 3 ]
	};
	text = text.slice( 0, m.index ) + text.slice( m.index + m[ 0 ].length - 1 );
	bases = {};
	callRe = new RegExp( '(?<![\\w.])' + name + '\\(', 'g' );
	out = '';
	last = 0;
	c = callRe.exec( text );
	while ( c ) {
		open = c.index + name.length;
		end = closing( text, open );
		args = splitArgs( text.slice( open + 1, end ) );
		if ( args.length !== params.length ) {
			throw new Error( FILE + ': `' + name + '` called with ' + args.length + ' arguments' );
		}
		if ( !/^o\w+$/.test( args[ shape.off ] ) ) {
			throw new Error( FILE + ': `' + name + '` offset `' + args[ shape.off ] + '` is not an `oX` constant' );
		}
		key = args[ shape.s1 ] + ',' + args[ shape.s2 ] + ',' + args[ shape.off ];
		if ( !bases[ key ] ) {
			bases[ key ] = {
				'name': 'b' + args[ shape.off ].slice( 1 ),
				's1': args[ shape.s1 ],
				's2': args[ shape.s2 ],
				'off': args[ shape.off ]
			};
		}
		// A 0-based helper whose two index arguments both end in ` - 1` uses
		// the 1-based base with the ` - 1` dropped; otherwise the offset itself.
		ia = args[ shape.i ];
		ja = args[ shape.j ];
		useBase = !zero || ( minusOne( ia ) !== null && minusOne( ja ) !== null );
		if ( zero && useBase ) {
			ia = minusOne( ia );
			ja = minusOne( ja );
		}
		expr = ( useBase ? bases[ key ].name : args[ shape.off ] ) + [ [ ia, shape.s1 ], [ ja, shape.s2 ] ].map( function term( p ) {
			var a = p[ 0 ];
			if ( !useBase && a === '0' ) {
				return '';
			}
			return ( a === '1' ) ? ' + ' + args[ p[ 1 ] ] : ' + ( ' + paren( a ) + ' * ' + args[ p[ 1 ] ] + ' )';
		}).join( '' );
		if ( useBase ) {
			bases[ key ].used = true;
		}
		if ( shape.arr >= 0 ) {
			expr = args[ shape.arr ] + '[ ' + expr + ' ]';
		}
		if ( shape.val >= 0 ) {
			expr += ' = ' + args[ shape.val ];
		} else {
			expr = wrap( expr, text, c.index, end + 1 );
		}
		out += text.slice( last, c.index ) + expr;
		last = end + 1;
		callRe.lastIndex = last;
		c = callRe.exec( text );
	}
	text = out + text.slice( last );
	Object.keys( bases ).forEach( function declare( k ) {
		var b = bases[ k ];
		var decl;
		if ( !b.used ) {
			return;
		}
		// After the last of the offset's and strides' declarations (when declared here).
		decl = null;
		[ b.off, b.s1, b.s2 ].forEach( function find( v ) {
			var d = new RegExp( '\\n(\\t+)(?:const|let|var) ' + v + ' = [^;]+;\\n' ).exec( text );
			if ( d && ( !decl || d.index > decl.index ) ) {
				decl = d;
			}
		});
		if ( !decl || !new RegExp( 'const ' + b.off + ' = ' ).test( text ) ) {
			throw new Error( FILE + ': no `const ' + b.off + '` declaration' );
		}
		if ( new RegExp( 'const ' + b.name + ' = ' ).test( text ) ) {
			return;
		}
		if ( new RegExp( '\\b' + b.name + '\\b' ).test( text.replace( new RegExp( '\\b' + b.name + ' \\+', 'g' ), '' ) ) ) {
			throw new Error( FILE + ': `' + b.name + '` is already declared' );
		}
		text = text.slice( 0, decl.index + decl[ 0 ].length ) + decl[ 1 ] + 'const ' + b.name + ' = ' + b.off + ' - ' + b.s1 + ' - ' + b.s2 + '; // 1-based ( i, j ): ' + b.name + ' + ( i * ' + b.s1 + ' ) + ( j * ' + b.s2 + ' )\n' + text.slice( decl.index + decl[ 0 ].length );
	});
	return text;
}
