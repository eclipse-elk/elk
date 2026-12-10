/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 * 
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.core.data;

import java.util.ArrayList;
import java.util.List;

/** Bracketed list syntax shared by text resources, JSON and XMI. */
final class ListOptionSyntax {

    private ListOptionSyntax() {
    }

    static List<String> split(final String input) {
        String list = input.trim();
        int closing = list.length() - 1;
        if (closing < 1 || list.charAt(0) != '[' || list.charAt(closing) != ']') {
            return null;
        }

        List<String> elements = new ArrayList<>();
        int start = skipWhitespace(list, 1);
        while (start < closing) {
            int end = start;
            if (isQuote(list.charAt(start))) {
                char delimiter = list.charAt(end++);
                while (end < closing && list.charAt(end) != delimiter) {
                    end += list.charAt(end) == '\\' ? 2 : 1;
                }
                if (end >= closing) {
                    return null;
                }
                end++;
            } else {
                while (end < closing && list.charAt(end) != ',') {
                    char character = list.charAt(end++);
                    if (character == '[' || character == ']' || character == '"' || character == '\'') {
                        return null;
                    }
                }
            }

            String element = list.substring(start, end).trim();
            if (element.isEmpty()) {
                return null;
            }
            elements.add(element);
            start = skipWhitespace(list, end);
            if (start == closing) {
                break;
            }
            if (list.charAt(start) != ',') {
                return null;
            }
            start = skipWhitespace(list, start + 1);
            if (start == closing) {
                return null;
            }
        }
        return elements;
    }

    private static int skipWhitespace(final String text, final int from) {
        int position = from;
        while (position < text.length() && Character.isWhitespace(text.charAt(position))) {
            position++;
        }
        return position;
    }

    static boolean isQuoted(final String literal) {
        return !literal.isEmpty() && isQuote(literal.charAt(0));
    }

    private static boolean isQuote(final char character) {
        return character == '"' || character == '\'';
    }

    static String unquote(final String literal) {
        int closing = literal.length() - 1;
        char delimiter = literal.charAt(0);
        if (closing < 1 || literal.charAt(closing) != delimiter) {
            return null;
        }
        StringBuilder value = new StringBuilder();
        for (int i = 1; i < closing; i++) {
            char current = literal.charAt(i);
            if (current == delimiter) {
                return null;
            }
            if (current != '\\') {
                value.append(current);
                continue;
            }

            if (++i == closing) {
                return null;
            }
            switch (literal.charAt(i)) {
            case '\\': value.append('\\'); break;
            case '\'': value.append('\''); break;
            case '"': value.append('"'); break;
            case '/': value.append('/'); break;
            case 'b': value.append('\b'); break;
            case 'f': value.append('\f'); break;
            case 'n': value.append('\n'); break;
            case 'r': value.append('\r'); break;
            case 't': value.append('\t'); break;
            case 'u':
                if (i + 4 >= closing) {
                    return null;
                }
                try {
                    value.append((char) Integer.parseInt(literal.substring(i + 1, i + 5), 16));
                } catch (NumberFormatException exception) {
                    return null;
                }
                i += 4;
                break;
            default:
                return null;
            }
        }
        return value.toString();
    }

    static String quote(final String value) {
        StringBuilder literal = new StringBuilder("\"");
        for (int i = 0; i < value.length(); i++) {
            char current = value.charAt(i);
            switch (current) {
            case '\\': literal.append("\\\\"); break;
            case '"': literal.append("\\\""); break;
            case '\b': literal.append("\\b"); break;
            case '\f': literal.append("\\f"); break;
            case '\n': literal.append("\\n"); break;
            case '\r': literal.append("\\r"); break;
            case '\t': literal.append("\\t"); break;
            default:
                if (current < ' ') {
                    String hex = Integer.toHexString(current);
                    literal.append("\\u0000", 0, 6 - hex.length()).append(hex);
                } else {
                    literal.append(current);
                }
                break;
            }
        }
        return literal.append('"').toString();
    }
}
