/*******************************************************************************
 * Copyright (c) 2020 Kiel University and others.
 * 
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 * 
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later  *******************************************************************************/
package org.eclipse.elk.core.util;

import static org.junit.Assert.assertEquals;

import java.util.EnumSet;

import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.ContentAlignment;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.Test;

/**
 * Class for testing methods in ElkUtil
 */
public class ElkUtilTest {

    private static final double TOLERANCE = 1e-9;

    /** A port keeps its position along its side if the node had no extent there and thus no ratio to scale it by. */
    @Test
    public void resizeNodeWithoutSizeTest() {
        for (double position : new double[] { 0, 3 }) {
            assertPortAfterResize(0, 0, PortSide.NORTH, position, 0, position, 0);
            assertPortAfterResize(0, 0, PortSide.EAST, 0, position, 40, position);
            assertPortAfterResize(0, 0, PortSide.SOUTH, position, 0, position, 60);
            assertPortAfterResize(0, 0, PortSide.WEST, 0, position, 0, position);
        }
    }

    /** Only the side without an extent loses the ratio, the other one still scales. */
    @Test
    public void resizeNodeWithoutHeightTest() {
        assertPortAfterResize(20, 0, PortSide.NORTH, 5, 0, 10, 0);
        assertPortAfterResize(20, 0, PortSide.WEST, 0, 3, 0, 3);
    }

    @Test
    public void resizeNodeWithSizeTest() {
        assertPortAfterResize(20, 20, PortSide.NORTH, 5, 0, 10, 0);
        assertPortAfterResize(20, 20, PortSide.EAST, 20, 5, 40, 15);
        assertPortAfterResize(20, 20, PortSide.SOUTH, 5, 20, 10, 60);
        assertPortAfterResize(20, 20, PortSide.WEST, 0, 5, 0, 15);
    }

    /** Resizes a node of the given size with a single port to 40 x 60 and checks the new position of the port. */
    private static void assertPortAfterResize(final double width, final double height, final PortSide side,
            final double x, final double y, final double expectedX, final double expectedY) {

        ElkNode node = ElkGraphUtil.createNode(ElkGraphUtil.createGraph());
        node.setDimensions(width, height);
        ElkPort port = ElkGraphUtil.createPort(node);
        port.setProperty(CoreOptions.PORT_SIDE, side);
        port.setLocation(x, y);

        ElkUtil.resizeNode(node, 40, 60, true, true);

        assertEquals("x of the port on side " + side, expectedX, port.getX(), TOLERANCE);
        assertEquals("y of the port on side " + side, expectedY, port.getY(), TOLERANCE);
    }

    @Test
    public void translateWithContentAlignmentTest() {
        // Imagine a graph with one node that has inner behavior.
        // If this node is resized, the contents of said node should be alignment
        // based on the ContentAlignment specific by the parent of the node.
        
        // Test no alignment set
        {
            ElkNode parent = createContentAlignmentTestGraph(null);
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(0 , innerBehavior.getX(), 1);
            assertEquals(0 , innerBehavior.getY(), 1);
        }
        // Test top left
        {
            ElkNode parent = createContentAlignmentTestGraph(ContentAlignment.topLeft());
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(0 , innerBehavior.getX(), 1);
            assertEquals(0 , innerBehavior.getY(), 1);
        }
        // Test top center
        {
            ElkNode parent = createContentAlignmentTestGraph(ContentAlignment.topCenter());
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(10 , innerBehavior.getX(), 1);
            assertEquals(0 , innerBehavior.getY(), 1);
        }
        // Test top right
        {
            ElkNode parent = createContentAlignmentTestGraph(EnumSet.of(ContentAlignment.V_TOP, ContentAlignment.H_RIGHT));
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(20 , innerBehavior.getX(), 1);
            assertEquals(0 , innerBehavior.getY(), 1);
        }
        // Test center left
        {
            ElkNode parent = createContentAlignmentTestGraph(EnumSet.of(ContentAlignment.V_CENTER, ContentAlignment.H_LEFT));
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(0 , innerBehavior.getX(), 1);
            assertEquals(10 , innerBehavior.getY(), 1);
        }
        // Test center center
        {
            ElkNode parent = createContentAlignmentTestGraph(ContentAlignment.centerCenter());
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(10 , innerBehavior.getX(), 1);
            assertEquals(10 , innerBehavior.getY(), 1);
        }
        // Test center right
        {
            ElkNode parent = createContentAlignmentTestGraph(EnumSet.of(ContentAlignment.V_CENTER, ContentAlignment.H_RIGHT));
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(20 , innerBehavior.getX(), 1);
            assertEquals(10 , innerBehavior.getY(), 1);
        }
        // Test bottom left
        {
            ElkNode parent = createContentAlignmentTestGraph(EnumSet.of(ContentAlignment.V_BOTTOM, ContentAlignment.H_LEFT));
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(0 , innerBehavior.getX(), 1);
            assertEquals(20 , innerBehavior.getY(), 1);
        }
        // Test bottom center
        {
            ElkNode parent = createContentAlignmentTestGraph(EnumSet.of(ContentAlignment.V_BOTTOM, ContentAlignment.H_CENTER));
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(10 , innerBehavior.getX(), 1);
            assertEquals(20 , innerBehavior.getY(), 1);
        }
        // Test bottom right
        {
            ElkNode parent = createContentAlignmentTestGraph(ContentAlignment.bottomRight());
            ElkNode node = parent.getChildren().get(0);
            ElkNode innerBehavior = node.getChildren().get(0);
            ElkUtil.translate(parent.getChildren().get(0), new KVector(120, 120), new KVector(100, 100));
            assertEquals(20 , innerBehavior.getX(), 1);
            assertEquals(20 , innerBehavior.getY(), 1);
        }
    }
    
    /**
     * Creates a graph with one node with inner behavior.
     * @param contentAlignment The content alignment of the graph.
     * @return The graph with one node with dimension (100, 100) and inner behavior of dimension (80, 80)
     */
    public ElkNode createContentAlignmentTestGraph(final EnumSet<ContentAlignment> contentAlignment) {
        ElkNode parent = ElkGraphUtil.createGraph();
        ElkNode node = ElkGraphUtil.createNode(parent);
        node.setProperty(CoreOptions.CONTENT_ALIGNMENT, contentAlignment);
        ElkNode innerBehavior = ElkGraphUtil.createNode(node);
        node.setDimensions(100, 100);
        innerBehavior.setDimensions(80, 80);
        return parent;
    }
}
