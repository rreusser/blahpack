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
	src = inline( src, n );
}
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
