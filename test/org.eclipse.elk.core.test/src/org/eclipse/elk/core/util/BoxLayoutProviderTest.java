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
package org.eclipse.elk.core.util;

import static org.junit.Assert.assertEquals;

import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.BoxLayouterOptions;
import org.eclipse.elk.core.util.BoxLayoutProvider.PackingMode;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Tests for {@link BoxLayoutProvider}'s grouping packing modes with {@code expandNodes}. Expanding a box to the size it
 * already has is a no-op and must not trip the assertions in {@code Group.setWidth} and {@code Group.setHeight}
 * (Tycho runs the tests with assertions enabled).
 */
public class BoxLayoutProviderTest {

    private static final double TOLERANCE = 1e-9;
    /** The box algorithm's default padding. */
    private static final double PADDING = 15;
    private static final double NODE_WIDTH = 60;
    private static final double NODE_HEIGHT = 40;

    @BeforeClass
    public static void initMetaDataService() {
        // registers the option types with ElkReflect, so that default values such as the padding can be cloned
        LayoutMetaDataService.getInstance();
    }

    /**
     * The tallest box of a row already has the row's height.
     *
     * <pre>
     * algorithm: box
     * elk.box.packingMode: GROUP_INC
     * expandNodes: true
     * node a { layout [ size: 60, 40 ] }
     * </pre>
     */
    @Test
    public void testExpandToCurrentHeight() {
        for (PackingMode mode : new PackingMode[] { PackingMode.GROUP_INC, PackingMode.GROUP_DEC,
                PackingMode.GROUP_MIXED }) {
            ElkNode graph = createGraph(mode);
            ElkNode node = graph.getChildren().get(0);

            new BoxLayoutProvider().layout(graph, new BasicProgressMonitor());

            assertEquals(mode.toString(), PADDING, node.getX(), TOLERANCE);
            assertEquals(mode.toString(), PADDING, node.getY(), TOLERANCE);
            assertEquals(mode.toString(), NODE_WIDTH, node.getWidth(), TOLERANCE);
            assertEquals(mode.toString(), NODE_HEIGHT, node.getHeight(), TOLERANCE);
            assertEquals(mode.toString(), NODE_WIDTH + 2 * PADDING, graph.getWidth(), TOLERANCE);
            assertEquals(mode.toString(), NODE_HEIGHT + 2 * PADDING, graph.getHeight(), TOLERANCE);
        }
    }

    /**
     * The last box of a row already fills the row's width; a minimum height makes the row taller than the box.
     *
     * <pre>
     * algorithm: box
     * elk.box.packingMode: GROUP_DEC
     * expandNodes: true
     * nodeSize.minimum: "(0, 500)"
     * node a { layout [ size: 60, 40 ] }
     * </pre>
     */
    @Test
    public void testExpandToCurrentWidth() {
        ElkNode graph = createGraph(PackingMode.GROUP_DEC);
        graph.setProperty(BoxLayouterOptions.NODE_SIZE_MINIMUM, new KVector(0, 500));
        ElkNode node = graph.getChildren().get(0);

        new BoxLayoutProvider().layout(graph, new BasicProgressMonitor());

        // The minimum height minus the padding is the minimum height of the content including the padding, so the
        // node grows to 500 - 2 * 15 - 2 * 15 = 440 and the graph to 470.
        assertEquals(PADDING, node.getX(), TOLERANCE);
        assertEquals(PADDING, node.getY(), TOLERANCE);
        assertEquals(NODE_WIDTH, node.getWidth(), TOLERANCE);
        assertEquals(440, node.getHeight(), TOLERANCE);
        assertEquals(NODE_WIDTH + 2 * PADDING, graph.getWidth(), TOLERANCE);
        assertEquals(470, graph.getHeight(), TOLERANCE);
    }

    private static ElkNode createGraph(final PackingMode mode) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(BoxLayouterOptions.BOX_PACKING_MODE, mode);
        graph.setProperty(BoxLayouterOptions.EXPAND_NODES, true);
        ElkNode node = ElkGraphUtil.createNode(graph);
        node.setDimensions(NODE_WIDTH, NODE_HEIGHT);
        return graph;
    }

}
