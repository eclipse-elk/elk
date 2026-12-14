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

import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Collection;
import java.util.EnumSet;
import java.util.List;

import org.eclipse.elk.alg.layered.options.DirectionCongruency;
import org.eclipse.elk.alg.layered.options.LayeredMetaDataProvider;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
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

/** Minimum dimensions must stay in the same coordinate system as compound node dimensions. */
@RunWith(Parameterized.class)
public class CompoundNodeMinimumSizeTest {

    private static final double EPSILON = 0.001;

    private final Direction direction;
    private final DirectionCongruency congruency;
    private final HierarchyHandling hierarchyHandling;

    @BeforeClass
    public static void initializeLayout() {
        // Tycho's test harness does not automatically discover the layout providers.
        LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(
                new CoreOptions(), new LayeredMetaDataProvider());
    }

    public CompoundNodeMinimumSizeTest(final Direction direction, final DirectionCongruency congruency,
            final HierarchyHandling hierarchyHandling) {
        this.direction = direction;
        this.congruency = congruency;
        this.hierarchyHandling = hierarchyHandling;
    }

    @Parameters(name = "{0}, {1}, {2}")
    public static Collection<Object[]> configurations() {
        List<Object[]> configurations = new ArrayList<>();
        for (Direction direction : new Direction[] {Direction.RIGHT, Direction.DOWN, Direction.LEFT, Direction.UP}) {
            for (DirectionCongruency congruency : DirectionCongruency.values()) {
                for (HierarchyHandling hierarchy : new HierarchyHandling[] {
                        HierarchyHandling.INCLUDE_CHILDREN, HierarchyHandling.SEPARATE_CHILDREN}) {
                    configurations.add(new Object[] {direction, congruency, hierarchy});
                }
            }
        }
        return configurations;
    }

    @Test
    public void compoundNodeContainsItsWideTitle() {
        ElkNode graph = createGraph();
        ElkNode container = graph.getChildren().get(0);
        ElkLabel title = ElkGraphUtil.createLabel(container);
        title.setText("CreateAccount");
        title.setDimensions(109, 17);
        title.setProperty(LayeredOptions.NODE_LABELS_PLACEMENT,
                EnumSet.of(NodeLabelPlacement.INSIDE, NodeLabelPlacement.H_CENTER, NodeLabelPlacement.V_TOP));

        layout(graph);

        assertTrue("Compound node must reserve the title width and padding", container.getWidth() + EPSILON >= 119);
        assertTrue("Title must not extend past the left border", title.getX() >= -EPSILON);
        assertTrue("Title must not extend past the right border",
                title.getX() + title.getWidth() <= container.getWidth() + EPSILON);
    }

    @Test
    public void compoundNodeRespectsAsymmetricMinimumSize() {
        ElkNode graph = createGraph();
        ElkNode container = graph.getChildren().get(0);
        container.setProperty(LayeredOptions.NODE_SIZE_MINIMUM, new KVector(300, 160));

        layout(graph);

        assertTrue("Minimum width must not be used as minimum height", container.getWidth() + EPSILON >= 300);
        assertTrue("Minimum height must not be used as minimum width", container.getHeight() + EPSILON >= 160);
    }

    @Test
    public void rootGraphRespectsAsymmetricMinimumSize() {
        ElkNode graph = createGraph();
        graph.setProperty(LayeredOptions.NODE_SIZE_MINIMUM, new KVector(400, 200));

        layout(graph);

        assertTrue("Root minimum width", graph.getWidth() + EPSILON >= 400);
        assertTrue("Root minimum height", graph.getHeight() + EPSILON >= 200);
    }

    private ElkNode createGraph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        configure(graph);
        ElkNode container = ElkGraphUtil.createNode(graph);
        configure(container);
        container.setProperty(LayeredOptions.PADDING, new ElkPadding(7, 5, 1, 5));
        container.setProperty(LayeredOptions.NODE_LABELS_PADDING, new ElkPadding(0));
        ElkNode child = ElkGraphUtil.createNode(container);
        child.setDimensions(66, 74);
        return graph;
    }

    private void configure(final ElkNode graph) {
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.DIRECTION, direction);
        graph.setProperty(LayeredOptions.DIRECTION_CONGRUENCY, congruency);
        graph.setProperty(LayeredOptions.HIERARCHY_HANDLING, hierarchyHandling);
        graph.setProperty(LayeredOptions.NODE_SIZE_CONSTRAINTS,
                EnumSet.of(SizeConstraint.NODE_LABELS, SizeConstraint.MINIMUM_SIZE));
    }

    private void layout(final ElkNode graph) {
        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
    }
}
