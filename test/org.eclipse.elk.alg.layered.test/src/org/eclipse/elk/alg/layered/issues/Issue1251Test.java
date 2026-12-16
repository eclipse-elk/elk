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
package org.eclipse.elk.alg.layered.issues;

import static org.junit.Assert.assertTrue;

import java.util.List;

import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Checks the spacing between connected components after Layered compaction.
 */
public class Issue1251Test {

    private static final double SPACING = 20;
    private static final double EPSILON = 0.000001;

    @BeforeClass
    public static void initializeLayout() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    @Test
    public void preservesSpacingBetweenIsolatedNodes() {
        // [A]    [B]    [C]
        int[][] dimensions = {{10, 10}, {20, 50}, {30, 50}};
        assertComponentSpacing(layout(dimensions, 1, true), 1);
    }

    @Test
    public void preservesSpacingBetweenComponentsWithEdges() {
        // [A] --> [B]    [C] --> [D]
        int[][] dimensions = {{70, 100}, {80, 30}, {60, 70}, {80, 80}};
        assertComponentSpacing(layout(dimensions, 2, true), 2);
    }

    @Test
    public void keepsCoordinatesFiniteForMultiRectangleHulls() {
        // [A] --> [B]
        // [C] --> [D]
        // Keep the dimensions of the reproducer. Inflating these hulls for the constraint scanline creates a cycle.
        int[][] dimensions = {{83, 1}, {84, 28}, {35, 4}, {72, 58}};
        assertComponentSpacing(layout(dimensions, 2, true), 2);
    }

    @Test
    public void stillCompactsWhenSpacingIsPreserved() {
        // [A]    [B]    [C]    [D]
        int[][] dimensions = {{10, 40}, {40, 10}, {20, 20}, {40, 80}};
        ElkNode initial = layout(dimensions, 1, false);
        ElkNode compacted = layout(dimensions, 1, true);
        assertComponentSpacing(compacted, 1);
        assertTrue("Compaction should reduce the layout area",
                compacted.getWidth() * compacted.getHeight() < initial.getWidth() * initial.getHeight());
    }

    private ElkNode layout(final int[][] dimensions, final int nodesPerComponent, final boolean compact) {
        ElkNode root = ElkGraphUtil.createGraph();
        root.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        root.setProperty(CoreOptions.SEPARATE_CONNECTED_COMPONENTS, true);
        root.setProperty(CoreOptions.SPACING_COMPONENT_COMPONENT, SPACING);
        root.setProperty(LayeredOptions.COMPACTION_CONNECTED_COMPONENTS, compact);

        for (int i = 0; i < dimensions.length; i++) {
            ElkNode node = ElkGraphUtil.createNode(root);
            node.setDimensions(dimensions[i][0], dimensions[i][1]);
            if (i % nodesPerComponent != 0) {
                ElkGraphUtil.createSimpleEdge(root.getChildren().get(i - 1), node);
            }
        }

        new RecursiveGraphLayoutEngine().layout(root, new NullElkProgressMonitor());
        return root;
    }

    /**
     * Checks every pair of nodes in different components. Each component occupies a consecutive block in the child
     * list. For example, with components {@code A -> B} and {@code C -> D}, we compare C and D with both A and B.
     * Each pair needs a gap of at least {@link #SPACING} along either the horizontal or vertical axis.
     */
    private void assertComponentSpacing(final ElkNode root, final int nodesPerComponent) {
        assertTrue(Double.isFinite(root.getWidth()) && Double.isFinite(root.getHeight()));
        List<ElkNode> nodes = root.getChildren();
        for (int i = 0; i < nodes.size(); i++) {
            ElkNode a = nodes.get(i);
            assertTrue(Double.isFinite(a.getX()) && Double.isFinite(a.getY()));
            int componentStart = i - i % nodesPerComponent;
            for (int j = 0; j < componentStart; j++) {
                ElkNode b = nodes.get(j);
                double xGap = Math.max(a.getX() - (b.getX() + b.getWidth()), b.getX() - (a.getX() + a.getWidth()));
                double yGap = Math.max(a.getY() - (b.getY() + b.getHeight()), b.getY() - (a.getY() + a.getHeight()));
                assertTrue("Nodes " + i + " and " + j + " are too close", Math.max(xGap, yGap) >= SPACING - EPSILON);
            }
        }
    }
}
