'use strict';

// ESLint rule: spec-index-base
//
// The `@param` of every index the spec marks `base: 0` says the index is
// 0-based, and never that it is 1-based; one the spec marks `none: -1` also
// says what -1 means (CONVENTIONS S12). An integer array that holds no
// positions (role index without base) does not call itself 0-based. The spec fields come from
// INDEX_POSITIONS in bin/spec-gen/build.cjs (arrays) and spec overrides
// (scalars). Checked on the exported function of base.js, strided.js and
// <routine>.js.
//
// Fix: append "(0-based)" to the description (autofixed when it states no
// base at all). A description that says 1-based, or omits -1, is fixed by hand.

var specTarget = require( '../../lib/spec-target.cjs' );

function leadingJSDoc( source, fn ) {
	var node = fn;
	var comments;
	if ( fn.parent && fn.parent.type === 'ExportDefaultDeclaration' ) {
		node = fn.parent;
	}
	comments = source.getCommentsBefore( node ).filter( function f( x ) {
		return x.type === 'Block' && x.value.charAt( 0 ) === '*';
	});
	return comments[ comments.length - 1 ] || null;
}

var ZERO_RE = /\b0-based\b|zero-based/i;
var ONE_RE = /\b1-based\b|one-based/i;
var REF_RE = /reference(?:'s)?\s+(?:\S+\s+){0,3}1-based|1-based\s+(?:\S+\s+){0,3}(?:in|of|as in)\s+the\s+reference/i;
var NONE_RE = /(?:^|[^\w.])-1\b/;

var rule = {
	'meta': {
		'type': 'problem',
		'docs': {
			'description': 'the @param of a 0-based index (spec base: 0) says it is 0-based (CONVENTIONS S12)'
		},
		'fixable': 'code',
		'schema': [],
		'messages': {
			'missing': '`{{name}}` is 0-based (spec base: 0; CONVENTIONS S12), but its @param does not say so: add "0-based".',
			'oneBased': '`{{name}}` is 0-based (spec base: 0; CONVENTIONS S12), but its @param says 1-based.',
			'pendingZero': '`{{name}}` is 1-based in the spec (listed in bin/spec-gen/index-base-pending.json, ticket 0174), but its @param calls it 0-based: the spec or the code is wrong.',
			'notPosition': '`{{name}}` holds no positions (an integer array not in INDEX_POSITIONS, bin/spec-gen/build.cjs), but its @param calls it 0-based.',
			'none': '`{{name}}` stores -1 where the reference stores 0 ("none"; spec none: -1; CONVENTIONS S12), but its @param does not mention -1.'
		}
	},
	'create': function create( context ) {
		var source = context.sourceCode || context.getSourceCode();
		return {
			'Program:exit': function onExit( program ) {
				var r = specTarget.resolve( context, program );
				var doc;
				var lines;
				var start;
				if ( !r || !r.matches ) {
					return;
				}
				doc = leadingJSDoc( source, r.fn );
				if ( !doc ) {
					return;
				}
				start = doc.range[ 0 ] + 2;
				lines = doc.value.split( '\n' );
				r.spec.params.forEach( function each( p ) {
					var off = 0;
					var m;
					var i;
					var re;
					if ( p.base !== 0 && p.role !== 'index' && !p.index ) {
						return;
					}
					re = new RegExp( '@param\\s+\\{[^}]*\\}\\s+\\[?' + p.name + '\\]?\\s+-\\s+(.*)$', 'i' );
					for ( i = 0; i < lines.length; i++ ) {
						m = re.exec( lines[ i ] );
						if ( m ) {
							break;
						}
						off += lines[ i ].length + 1;
					}
					if ( !m ) {
						return; // spec-jsdoc reports a missing @param
					}
					var desc = m[ 1 ];
					// Continuation lines up to the next tag belong to the description.
					var j = i + 1;
					while ( j < lines.length && !/^\s*\*\s*@/.test( lines[ j ] ) && !/^\s*\*?\s*$/.test( lines[ j ] ) ) {
						desc += ' ' + lines[ j ].replace( /^\s*\*\s?/, '' );
						j += 1;
					}
					var loc = source.getLocFromIndex( start + off );
					if ( p.base !== 0 && p.index ) {
						// A scalar index still 1-based (bin/spec-gen/index-base-pending.json); one that mentions
						// both bases ("1-based, unlike `ISUPPZ`, which is 0-based") is left alone.
						if ( ZERO_RE.test( desc ) && !ONE_RE.test( desc ) ) {
							context.report( { 'loc': loc, 'messageId': 'pendingZero', 'data': { 'name': p.name } } );
						}
						return;
					}
					if ( p.base !== 0 ) {
						if ( ZERO_RE.test( desc ) ) {
							var e0 = start + off + lines[ i ].length;
							context.report({
								'loc': loc,
								'messageId': 'notPosition',
								'data': { 'name': p.name },
								'fix': / \(0-based\)/.test( lines[ i ] ) ? function fix( fixer ) {
									return fixer.replaceTextRange( [ e0 - lines[ i ].length, e0 ], lines[ i ].replace( / \(0-based\)/, '' ) );
								} : null
							});
						}
						return;
					}
					if ( ONE_RE.test( desc.replace( new RegExp( REF_RE.source, 'gi' ), '' ) ) ) {
						context.report( { 'loc': loc, 'messageId': 'oneBased', 'data': { 'name': p.name } } );
						return;
					}
					if ( !ZERO_RE.test( desc ) ) {
						var end = start + off + lines[ i ].length;
						context.report({
							'loc': loc,
							'messageId': 'missing',
							'data': { 'name': p.name },
							'fix': ( j === i + 1 ) ? function fix( fixer ) {
								var text = lines[ i ];
								var trimmed = text.replace( /\s+$/, '' );
								var dot = /\.$/.test( trimmed );
								var body = dot ? trimmed.slice( 0, -1 ) : trimmed;
								return fixer.replaceTextRange( [ end - text.length, end ], body + ' (0-based)' + ( dot ? '.' : '' ) );
							} : null
						});
					}
					if ( p.none !== void 0 && !NONE_RE.test( desc ) ) {
						context.report( { 'loc': loc, 'messageId': 'none', 'data': { 'name': p.name } } );
					}
				});
			}
		};
	}
};

module.exports = rule;
