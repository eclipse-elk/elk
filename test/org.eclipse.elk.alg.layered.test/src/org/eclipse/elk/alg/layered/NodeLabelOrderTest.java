/*******************************************************************************
 * Copyright (c) 2026 Obeo and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * SPDX-License-Identifier: EPL-2.0
 *******************************************************************************/
package org.eclipse.elk.alg.layered;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Collection;
import java.util.EnumSet;

import org.eclipse.elk.alg.layered.options.DirectionCongruency;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.math.ElkPadding;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.options.HierarchyHandling;
import org.eclipse.elk.core.options.NodeLabelPlacement;
import org.eclipse.elk.core.options.SizeConstraint;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkLabel;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** Node label reading order is independent of edge direction and direction congruency. */
@RunWith(Parameterized.class)
public class NodeLabelOrderTest {

    private static final double EPSILON = 0.001;

    private final Direction direction;
    private final DirectionCongruency congruency;
    private final HierarchyHandling hierarchyHandling;

    @BeforeClass
    public static void initializeLayout() {
        CompoundNodeMinimumSizeTest.initializeLayout();
    }

    public NodeLabelOrderTest(final Direction direction, final DirectionCongruency congruency,
            final HierarchyHandling hierarchyHandling) {
        this.direction = direction;
        this.congruency = congruency;
        this.hierarchyHandling = hierarchyHandling;
    }

    @Parameters(name = "{0}, {1}, {2}")
    public static Collection<Object[]> configurations() {
        return CompoundNodeMinimumSizeTest.configurations();
    }

    @Test
    public void centeredLabelsKeepTheirReadingOrder() {
        ElkNode graph = createGraph(NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_CENTER);
        layout(graph);
        assertLabelOrder(compartment(graph));
    }

    @Test
    public void sharedPlacementOptionsAreNotMirroredInPlace() {
        ElkNode graph = createGraph(NodeLabelPlacement.H_LEFT, NodeLabelPlacement.V_TOP);
        EnumSet<NodeLabelPlacement> expected =
                EnumSet.of(NodeLabelPlacement.INSIDE, NodeLabelPlacement.H_LEFT, NodeLabelPlacement.V_TOP);
        layout(graph);
        for (ElkLabel label : compartment(graph).getLabels()) {
            assertEquals("Input placement must survive coordinate transformations", expected,
                    label.getProperty(LayeredOptions.NODE_LABELS_PLACEMENT));
        }
        assertLabelOrder(compartment(graph));
    }

    @Test
    public void fiveLayoutsKeepLabelsAndDimensionsStable() {
        ElkNode graph = createGraph(NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_CENTER);
        ElkNode container = graph.getChildren().get(0);
        layout(graph);
        double width = container.getWidth();
        double height = container.getHeight();
        for (int iteration = 0; iteration < 5; iteration++) {
            if (iteration > 0) {
                layout(graph);
            }
            assertLabelOrder(compartment(graph));
            assertEquals("Stable width", width, container.getWidth(), EPSILON);
            assertEquals("Stable height", height, container.getHeight(), EPSILON);
            assertEquals("Title placement remains at the top",
                    EnumSet.of(NodeLabelPlacement.INSIDE, NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_TOP),
                    container.getLabels().get(0).getProperty(LayeredOptions.NODE_LABELS_PLACEMENT));
        }
    }

    @Test
    public void edgesStillFollowTheRequestedDirection() {
        ElkNode graph = createGraph(NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_CENTER);
        ElkNode target = graph.getChildren().get(0);
        ElkNode source = graph.getChildren().get(1);
        layout(graph);
        double dx = target.getX() + target.getWidth() / 2 - source.getX() - source.getWidth() / 2;
        double dy = target.getY() + target.getHeight() / 2 - source.getY() - source.getHeight() / 2;
        switch (direction) {
        case UP:
            assertTrue("Edge points up", dy < 0);
            break;
        case DOWN:
            assertTrue("Edge points down", dy > 0);
            break;
        case LEFT:
            assertTrue("Edge points left", dx < 0);
            break;
        case RIGHT:
            assertTrue("Edge points right", dx > 0);
            break;
        default:
            throw new AssertionError(direction);
        }
    }

    private ElkNode createGraph(final NodeLabelPlacement horizontal, final NodeLabelPlacement vertical) {
        ElkNode graph = ElkGraphUtil.createGraph();
        configure(graph);
        ElkNode container = ElkGraphUtil.createNode(graph);
        configure(container);
        container.setProperty(LayeredOptions.PADDING, new ElkPadding(7, 5, 1, 5));
        container.setProperty(LayeredOptions.NODE_LABELS_PADDING, new ElkPadding(0));
        ElkLabel title = ElkGraphUtil.createLabel(container);
        title.setText("CreateAccount");
        title.setDimensions(109, 17);
        title.setProperty(LayeredOptions.NODE_LABELS_PLACEMENT,
                EnumSet.of(NodeLabelPlacement.INSIDE, NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_TOP));
        ElkNode compartment = ElkGraphUtil.createNode(container);
        compartment.setProperty(LayeredOptions.NODE_SIZE_CONSTRAINTS,
                EnumSet.of(SizeConstraint.NODE_LABELS, SizeConstraint.MINIMUM_SIZE));
        compartment.setProperty(LayeredOptions.NODE_SIZE_MINIMUM, new KVector(11, 12));
        compartment.setProperty(LayeredOptions.NODE_LABELS_PADDING, new ElkPadding(0));
        EnumSet<NodeLabelPlacement> placement = EnumSet.of(NodeLabelPlacement.INSIDE, horizontal, vertical);
        String[] names = {"email", "password", "name", "validate", "cancel"};
        double[] widths = {44, 66, 45, 57, 50};
        double[] heights = {14, 16, 14, 15, 15};
        for (int index = 0; index < names.length; index++) {
            ElkLabel label = ElkGraphUtil.createLabel(compartment);
            label.setText(names[index]);
            label.setDimensions(widths[index], heights[index]);
            label.setProperty(LayeredOptions.NODE_LABELS_PLACEMENT, placement);
        }
        ElkNode source = ElkGraphUtil.createNode(graph);
        source.setDimensions(50, 40);
        ElkGraphUtil.createSimpleEdge(source, container);
        return graph;
    }

    private void configure(final ElkNode node) {
        node.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        node.setProperty(LayeredOptions.DIRECTION, direction);
        node.setProperty(LayeredOptions.DIRECTION_CONGRUENCY, congruency);
        node.setProperty(LayeredOptions.HIERARCHY_HANDLING, hierarchyHandling);
        node.setProperty(LayeredOptions.NODE_SIZE_CONSTRAINTS,
                EnumSet.of(SizeConstraint.NODE_LABELS, SizeConstraint.MINIMUM_SIZE));
    }

    private ElkNode compartment(final ElkNode graph) {
        return graph.getChildren().get(0).getChildren().get(0);
    }

    private void assertLabelOrder(final ElkNode node) {
        double previousBottom = 0;
        for (ElkLabel label : node.getLabels()) {
            assertTrue("Labels must read from email to cancel, but " + label.getText() + " is at y=" + label.getY(),
                    label.getY() + EPSILON >= previousBottom);
            previousBottom = label.getY() + label.getHeight();
        }
    }

    private void layout(final ElkNode graph) {
        // Layout output fixes compound sizes. Diagram connectors supply these constraints anew
        // for every invocation; restore them while keeping the previous geometry and label options.
        configure(graph);
        configure(graph.getChildren().get(0));
        compartment(graph).setProperty(LayeredOptions.NODE_SIZE_CONSTRAINTS,
                EnumSet.of(SizeConstraint.NODE_LABELS, SizeConstraint.MINIMUM_SIZE));
        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
    }
}
