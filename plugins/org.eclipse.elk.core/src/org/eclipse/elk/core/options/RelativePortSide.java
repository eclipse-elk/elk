/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.core.options;

/** Port sides relative to the flow of a layout. */
public enum RelativePortSide {
    /** Use the absolute port side. */
    UNDEFINED,
    /** In the direction of the flow. */
    FORWARD,
    /** Against the direction of the flow. */
    BACKWARD,
    /** To the left when facing in the direction of the flow. */
    LEFT,
    /** To the right when facing in the direction of the flow. */
    RIGHT;
}
