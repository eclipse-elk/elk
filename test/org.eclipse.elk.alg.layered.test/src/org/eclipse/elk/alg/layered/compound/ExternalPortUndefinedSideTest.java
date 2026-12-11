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
package org.eclipse.elk.alg.layered.compound;

import static org.junit.Assert.assertEquals;

import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.HierarchyHandling;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Under {@code INCLUDE_CHILDREN}, a port without a side on a node whose port constraints fix the sides, connected to
 * the node's children, must get a side. The node has no size and no size constraints, so neither the importer nor the
 * port's position gives the port a side before the compound graph preprocessor creates its external port dummy.
 *
 * <pre>
 * algorithm: layered
 * hierarchyHandling: INCLUDE_CHILDREN
 * node n {
 *     portConstraints: FIXED_SIDE
 *     port p
 *     node inner
 *     edge n.p -> inner
 * }
 * </pre>
 */
public class ExternalPortUndefinedSideTest {

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /** An edge from the port into the children puts the port on the west side. */
    @Test
    public void testEdgeIntoChildren() {
        ElkNode n = layout(false);
        ElkPort p = n.getPorts().get(0);

        assertEquals(PortSide.WEST, p.getProperty(CoreOptions.PORT_SIDE));
        assertEquals(0, p.getX(), 0);
    }

    /** The same graph with {@code edge inner -> n.p} puts the port on the east side. */
    @Test
    public void testEdgeOutOfChildren() {
        ElkNode n = layout(true);
        ElkPort p = n.getPorts().get(0);

        assertEquals(PortSide.EAST, p.getProperty(CoreOptions.PORT_SIDE));
        assertEquals(n.getWidth(), p.getX(), 0);
    }

    /** Lays out the graph, with the edge from {@code inner} to the port if {@code reversed}, and returns {@code n}. */
    private static ElkNode layout(final boolean reversed) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(CoreOptions.HIERARCHY_HANDLING, HierarchyHandling.INCLUDE_CHILDREN);
        ElkNode n = ElkGraphUtil.createNode(graph);
        n.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_SIDE);
        ElkPort p = ElkGraphUtil.createPort(n);
        ElkNode inner = ElkGraphUtil.createNode(n);
        if (reversed) {
            ElkGraphUtil.createSimpleEdge(inner, p);
        } else {
            ElkGraphUtil.createSimpleEdge(p, inner);
        }

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        return n;
    }
}
