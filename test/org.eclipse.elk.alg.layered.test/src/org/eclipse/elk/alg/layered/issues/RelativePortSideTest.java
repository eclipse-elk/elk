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
package org.eclipse.elk.alg.layered.issues;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import org.eclipse.elk.alg.layered.options.DirectionCongruency;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.options.HierarchyHandling;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.options.RelativePortSide;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/** Regression tests for flow-relative port sides in ELK Layered. */
public class RelativePortSideTest {

    private static final double EPSILON = 1e-6;

    @BeforeClass
    public static void initialize() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /**
     * All four ports on a fixed-side source connect to one target. For a rightward layout the
     * expected absolute sides are shown below. The test rotates the expectation through all four
     * layout directions and checks the port side and flush position for each direction congruency.
     *
     * <pre>
     *                    LEFT (north)
     *                        |
     * BACKWARD (west) --- [source] --- FORWARD (east)
     *                        |
     *                    RIGHT (south)
     *
     * All four ports connect to [target].
     * </pre>
     */
    @Test
    public void mapsEveryRelativeSideInBothCongruencies() {
        Direction[] directions = {Direction.RIGHT, Direction.LEFT, Direction.DOWN, Direction.UP};
        PortSide[][] expected = {
            {PortSide.EAST, PortSide.WEST, PortSide.NORTH, PortSide.SOUTH},
            {PortSide.WEST, PortSide.EAST, PortSide.SOUTH, PortSide.NORTH},
            {PortSide.SOUTH, PortSide.NORTH, PortSide.EAST, PortSide.WEST},
            {PortSide.NORTH, PortSide.SOUTH, PortSide.WEST, PortSide.EAST}
        };
        RelativePortSide[] relative = {
            RelativePortSide.FORWARD, RelativePortSide.BACKWARD, RelativePortSide.LEFT, RelativePortSide.RIGHT
        };
        for (DirectionCongruency congruency : DirectionCongruency.values()) {
            for (int i = 0; i < directions.length; i++) {
                ElkNode graph = graph(directions[i]);
                graph.setProperty(LayeredOptions.DIRECTION_CONGRUENCY, congruency);
                ElkNode node = node(graph, PortConstraints.FIXED_SIDE);
                ElkNode target = node(graph, PortConstraints.FREE);
                ElkPort[] ports = new ElkPort[relative.length];
                for (int j = 0; j < relative.length; j++) {
                    ports[j] = port(node, relative[j]);
                    ElkGraphUtil.createSimpleEdge(ports[j], target);
                }
                layout(graph);
                for (int j = 0; j < relative.length; j++) {
                    assertSide(ports[j], expected[i][j], 0);
                }
            }
        }
    }

    /**
     * Reuses the same graph with two aspect ratios. The fixed FORWARD port follows the effective
     * direction and overrides its initial WEST side. The absolute NORTH port keeps its side.
     * On the first layout the free source port follows its outgoing edge to the east even though
     * its relative side is set to BACKWARD.
     *
     * <pre>
     * Aspect ratio 2.0 (RIGHT)            Aspect ratio 0.5 (DOWN)
     *              NORTH                       [free]
     *                |                            |
     * [free] ----> [fixed]--FORWARD               v
     *                                             o NORTH
     *                                             |
     *                                          [fixed]
     *                                             |
     *                                             o FORWARD
     * </pre>
     */
    @Test
    public void resolvesEffectiveDirectionOnEachLayout() {
        ElkNode graph = graph(Direction.UNDEFINED);
        ElkNode node = node(graph, PortConstraints.FIXED_SIDE);
        ElkPort relative = port(node, RelativePortSide.FORWARD);
        relative.setProperty(LayeredOptions.PORT_SIDE, PortSide.WEST);
        ElkPort absolute = port(node, null);
        assertNull(absolute.getProperty(LayeredOptions.PORT_SIDE_RELATIVE));
        absolute.setProperty(LayeredOptions.PORT_SIDE, PortSide.NORTH);
        ElkPort free = port(node(graph, PortConstraints.FREE), RelativePortSide.BACKWARD);
        ElkGraphUtil.createSimpleEdge(free, node);

        graph.setProperty(LayeredOptions.ASPECT_RATIO, 2.0);
        layout(graph);
        assertSide(relative, PortSide.EAST, 0);
        assertSide(absolute, PortSide.NORTH, 0);
        assertSide(free, PortSide.EAST, 0);

        graph.setProperty(LayeredOptions.ASPECT_RATIO, 0.5);
        layout(graph);
        assertSide(relative, PortSide.SOUTH, 0);
        assertSide(absolute, PortSide.NORTH, 0);
        assertEquals(RelativePortSide.FORWARD, relative.getProperty(LayeredOptions.PORT_SIDE_RELATIVE));
    }

    /**
     * In a downward layout, both LEFT ports resolve to EAST. Their explicit indices put the port
     * created second above the port created first.
     *
     * <pre>
     * Flow v       +-------+
     *              |       o-- first  (index 0)
     *              |       o-- second (index 1)
     *              +-------+
     * </pre>
     */
    @Test
    public void preservesFixedOrderOnResolvedSide() {
        ElkNode graph = graph(Direction.DOWN);
        ElkNode node = node(graph, PortConstraints.FIXED_ORDER);
        ElkPort second = port(node, RelativePortSide.LEFT);
        ElkPort first = port(node, RelativePortSide.LEFT);
        first.setProperty(LayeredOptions.PORT_INDEX, 0);
        second.setProperty(LayeredOptions.PORT_INDEX, 1);
        layout(graph);
        assertSide(first, PortSide.EAST, 0);
        assertSide(second, PortSide.EAST, 0);
        assertTrue(first.getY() < second.getY());
    }

    /**
     * Lays out a parentless root with boundary ports twice. The flush port stays flush as the
     * direction changes and the other port keeps its explicit offset.
     *
     * <pre>
     * RIGHT                               DOWN
     * +--------------------+              +-------o-------+  flush
     * o --> [child] ------>+--o offset    |       v       |
     * +--------------------+              |    [child]    |
     * flush                               |       v       |
     *                                     +-------+-------+
     *                                             |
     *                                             o offset
     * </pre>
     */
    @Test
    public void laysOutBoundaryPortsAgainWithoutDerivingAnOffsetFromTheOldSide() {
        ElkNode graph = graph(Direction.RIGHT);
        graph.setProperty(LayeredOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_SIDE);
        ElkNode child = node(graph, PortConstraints.FREE);
        ElkPort flush = port(graph, RelativePortSide.BACKWARD);
        ElkPort offset = port(graph, RelativePortSide.FORWARD);
        offset.setProperty(LayeredOptions.PORT_BORDER_OFFSET, 3.0);
        ElkGraphUtil.createSimpleEdge(flush, child);
        ElkGraphUtil.createSimpleEdge(child, offset);
        layout(graph);
        assertSide(flush, PortSide.WEST, 0);
        assertSide(offset, PortSide.EAST, 3);

        graph.setProperty(LayeredOptions.DIRECTION, Direction.DOWN);
        layout(graph);
        assertSide(flush, PortSide.NORTH, 0);
        assertSide(offset, PortSide.SOUTH, 3);
        assertFalse(flush.hasProperty(LayeredOptions.PORT_BORDER_OFFSET));
    }

    /**
     * The included compound and its enclosing graph share the root's DOWN direction.
     * Its BACKWARD port is NORTH, and both edges are routed through it.
     *
     * <pre>
     *         [outside]
     *             |
     *             v
     * +-----------o-----------+  BACKWARD (NORTH)
     * |           v           |
     * |        [child]        |  compound requests UP
     * +-----------------------+
     * </pre>
     */
    @Test
    public void resolvesIncludedCompoundBoundaryInTheSharedDirection() {
        ElkNode graph = graph(Direction.DOWN);
        graph.setProperty(LayeredOptions.HIERARCHY_HANDLING, HierarchyHandling.INCLUDE_CHILDREN);
        ElkNode compound = node(graph, PortConstraints.FIXED_SIDE);
        compound.setProperty(LayeredOptions.DIRECTION, Direction.UP);
        ElkPort boundary = port(compound, RelativePortSide.BACKWARD);
        ElkEdge inner = ElkGraphUtil.createSimpleEdge(boundary, node(compound, PortConstraints.FREE));
        ElkEdge outer = ElkGraphUtil.createSimpleEdge(node(graph, PortConstraints.FREE), boundary);

        layout(graph);

        assertSide(boundary, PortSide.NORTH, 0);
        assertFalse(inner.getSections().isEmpty());
        assertFalse(outer.getSections().isEmpty());
    }

    /**
     * The enclosing graph resolves to RIGHT from its aspect ratio. The separate compound
     * uses DOWN internally, while its FORWARD port is EAST with or without the outer edge.
     *
     * <pre>
     * +-------------------+
     * | [child] --------->o --> [outside] (optional)
     * +-------------------+
     *                     FORWARD (EAST)
     * </pre>
     */
    @Test
    public void usesEnclosingDirectionForSeparateCompoundBoundary() {
        for (boolean hasOuterEdge : new boolean[] {false, true}) {
            ElkNode graph = graph(Direction.UNDEFINED);
            graph.setProperty(LayeredOptions.ASPECT_RATIO, 2.0);
            graph.setProperty(LayeredOptions.HIERARCHY_HANDLING, HierarchyHandling.SEPARATE_CHILDREN);
            assertSeparateBoundary(graph, graph, hasOuterEdge);
        }
    }

    /**
     * The enclosing node is included in the root's RIGHT layout. The separate compound's
     * FORWARD port therefore resolves to EAST, and the inner and outer edges meet at it.
     *
     * <pre>
     * root RIGHT
     * +-- enclosing requests DOWN --------------------+
     * | +-- separate compound DOWN --+                |
     * | | [child] ------------------>o --> [outside]  |
     * | +----------------------------+                |
     * +-----------------------------------------------+
     * </pre>
     */
    @Test
    public void usesSharedEnclosingDirectionWithinIncludedHierarchy() {
        ElkNode graph = graph(Direction.RIGHT);
        graph.setProperty(LayeredOptions.HIERARCHY_HANDLING, HierarchyHandling.INCLUDE_CHILDREN);
        ElkNode enclosing = node(graph, PortConstraints.FREE);
        enclosing.setProperty(LayeredOptions.DIRECTION, Direction.DOWN);
        assertSeparateBoundary(graph, enclosing, true);
    }

    private static void assertSeparateBoundary(final ElkNode graph, final ElkNode enclosing,
            final boolean hasOuterEdge) {
        ElkNode compound = node(enclosing, PortConstraints.FIXED_SIDE);
        compound.setProperty(LayeredOptions.HIERARCHY_HANDLING, HierarchyHandling.SEPARATE_CHILDREN);
        compound.setProperty(LayeredOptions.DIRECTION, Direction.DOWN);
        ElkPort boundary = port(compound, RelativePortSide.FORWARD);
        ElkEdge inner = ElkGraphUtil.createSimpleEdge(node(compound, PortConstraints.FREE), boundary);
        ElkEdge outer = hasOuterEdge
                ? ElkGraphUtil.createSimpleEdge(boundary, node(enclosing, PortConstraints.FREE)) : null;

        layout(graph);

        assertSide(boundary, PortSide.EAST, 0);
        double centerY = boundary.getY() + boundary.getHeight() / 2;
        ElkEdgeSection innerSection = inner.getSections().get(0);
        assertEquals(boundary.getX(), innerSection.getEndX(), EPSILON);
        assertEquals(centerY, innerSection.getEndY(), EPSILON);
        if (outer != null) {
            ElkEdgeSection outerSection = outer.getSections().get(0);
            assertEquals(compound.getX() + boundary.getX() + boundary.getWidth(),
                    outerSection.getStartX(), EPSILON);
            assertEquals(compound.getY() + centerY, outerSection.getStartY(), EPSILON);
        }
    }

    private static ElkNode graph(final Direction direction) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.DIRECTION, direction);
        return graph;
    }

    private static ElkNode node(final ElkNode parent, final PortConstraints constraints) {
        ElkNode node = ElkGraphUtil.createNode(parent);
        node.setDimensions(40, 40);
        node.setProperty(LayeredOptions.PORT_CONSTRAINTS, constraints);
        return node;
    }

    private static ElkPort port(final ElkNode node, final RelativePortSide side) {
        ElkPort port = ElkGraphUtil.createPort(node);
        port.setDimensions(4, 4);
        if (side != null) {
            port.setProperty(LayeredOptions.PORT_SIDE_RELATIVE, side);
        }
        return port;
    }

    private static void layout(final ElkNode graph) {
        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());
    }

    private static void assertSide(final ElkPort port, final PortSide side, final double offset) {
        assertEquals(side, port.getProperty(LayeredOptions.PORT_SIDE));
        double actual = switch (side) {
            case NORTH -> -port.getY() - port.getHeight();
            case EAST -> port.getX() - port.getParent().getWidth();
            case SOUTH -> port.getY() - port.getParent().getHeight();
            case WEST -> -port.getX() - port.getWidth();
            default -> throw new AssertionError(side);
        };
        assertEquals(side.toString(), offset, actual, EPSILON);
    }
}
